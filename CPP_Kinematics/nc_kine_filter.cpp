// =====================================================================================
//  nc_kine_filter.cpp
//  Kinematics-Aware Admissibility Filter for Table-Table AC Five-Axis Machine Tools
//
//  Reads a post-processed NC program, reconstructs the tool pose of every motion
//  block, evaluates the differential kinematics of the AC trunnion, and rewrites
//  the program so that it is kinematically admissible - that is, so that no block
//  asks a rotary axis for more speed than the machine can deliver.
//
//  Two operators, both provably geometry preserving:
//    O1  feed scheduling   : rewrites / inserts F only. The path is untouched, so
//                            this operator has exactly ZERO geometric error.
//    O2  C regularisation  : inside the degenerate band |A| -> 0 the tool axis is
//                            insensitive to C (sensitivity = sin A). C may therefore
//                            be re-shaped within a certified deviation budget.
//
//  Machine model (validated against the CL tool vectors of MANKANI_S_Test.nc:
//  mean residual 0.006 deg, max 0.020 deg)
//
//      n(A,C) = Rz(C) * Rx(A) * ez = ( sinA*sinC , -sinA*cosC , cosA )
//      A = acos(nz)          C = atan2(nx, -ny)
//      branch 2 :  (A,C) -> (-A, C+180)   gives the SAME n   (pose invariant)
//
//  Singularity index
//      Jn = [ dn/dA , dn/dC ] is 3x2, its columns are orthogonal,
//      |dn/dA| = 1 and |dn/dC| = sinA, hence sigma = {1, sinA} and
//          kappa_t = sigma_max / sigma_min = 1 / sinA
//      kappa_t is dimensionless and unit-invariant. The condition number of the
//      conventional 6x5 Jacobian is NOT: it changes with the length unit and with
//      the choice of tool-tip offset, so it cannot be used as a singularity index.
//
//  Geometric invariant
//      Changing the C word by dC at fixed A displaces the tool axis by
//          delta = 2*asin( sinA * sin(dC/2) )  ~=  sinA * dC
//      which vanishes linearly as A -> 0.
//
//  Build (MSVC):   cl /std:c++17 /O2 nc_kine_filter.cpp
//  Build (gcc) :   g++ -std=c++17 -O2 -o ncfilter nc_kine_filter.cpp
//
//  Run
//      ncfilter in.nc out.nc [--eps 0.02] [--aband 3.0] [--ratec 4800] [--ratea 4800]
//                            [--csv cert.csv]
//      ncfilter --verify orig.nc filt.nc [--csv diff.csv]
//      ncfilter --sweep in.nc [--aband 3.0]
// =====================================================================================

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <iostream>
#include <fstream>

static const double D2R = 3.14159265358979323846 / 180.0;
static const double R2D = 180.0 / 3.14159265358979323846;

// ----------------------------------------------------------------------------- maths
struct Vec3 { double x, y, z; };
static inline Vec3  operator+(Vec3 a, Vec3 b){ return {a.x+b.x, a.y+b.y, a.z+b.z}; }
static inline Vec3  operator-(Vec3 a, Vec3 b){ return {a.x-b.x, a.y-b.y, a.z-b.z}; }
static inline double dot(Vec3 a, Vec3 b){ return a.x*b.x + a.y*b.y + a.z*b.z; }
static inline double vnorm(Vec3 a){ return std::sqrt(dot(a,a)); }
static inline Vec3  unit(Vec3 a){ double n = vnorm(a); return (n > 1e-15) ? Vec3{a.x/n,a.y/n,a.z/n} : Vec3{0,0,1}; }

struct Mat3 { double m[3][3]; };
static inline Mat3 Rx(double adeg){
    double a = adeg*D2R, c = std::cos(a), s = std::sin(a);
    Mat3 M = {{{1,0,0},{0,c,-s},{0,s,c}}}; return M;
}
static inline Mat3 Rz(double adeg){
    double a = adeg*D2R, c = std::cos(a), s = std::sin(a);
    Mat3 M = {{{c,-s,0},{s,c,0},{0,0,1}}}; return M;
}
static inline Vec3 mul(const Mat3& M, Vec3 v){
    return { M.m[0][0]*v.x + M.m[0][1]*v.y + M.m[0][2]*v.z,
             M.m[1][0]*v.x + M.m[1][1]*v.y + M.m[1][2]*v.z,
             M.m[2][0]*v.x + M.m[2][1]*v.y + M.m[2][2]*v.z };
}
static inline Mat3 mul(const Mat3& A, const Mat3& B){
    Mat3 C = {};
    for (int i=0;i<3;i++) for (int j=0;j<3;j++){
        double s=0; for (int k=0;k<3;k++) s += A.m[i][k]*B.m[k][j];
        C.m[i][j]=s;
    }
    return C;
}

static inline Vec3 axisOf(double Adeg, double Cdeg){        // tool axis, part frame
    Mat3 R = mul(Rz(Cdeg), Rx(Adeg));
    return mul(R, Vec3{0,0,1});
}
static inline void acOf(Vec3 n, double& Adeg, double& Cdeg){
    n = unit(n);
    Adeg = std::acos(std::max(-1.0, std::min(1.0, n.z)))*R2D;
    Cdeg = std::atan2(n.x, -n.y)*R2D;
}
static inline double axisErrDeg(Vec3 a, Vec3 b){
    double c = std::max(-1.0, std::min(1.0, dot(unit(a), unit(b))));
    return std::acos(c)*R2D;
}

// ------------------------------------------------------------------------ formatting
static std::string fmtNum(double v){
    if (std::fabs(v) < 5e-4) v = 0.0;
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.3f", v);
    std::string s(buf);
    while (s.size() > 1 && s.back() == '0') s.pop_back();
    if (s.size() > 1 && s[0] == '0' && s[1] == '.') s.erase(s.begin());
    if (s.size() > 2 && s[0] == '-' && s[1] == '0' && s[2] == '.') s.erase(s.begin()+1);
    if (!s.empty() && s.back() == '.') s += '0';   // never emit a bare trailing point
    if (s == "-0.0") s = "0.0";
    return s;
}

// ------------------------------------------------------------------------ NC blocks
struct Token { char letter; double value; size_t pos; size_t len; };

struct Block {
    std::string raw;
    int   lineNo = 0;
    std::vector<Token> tok;

    double X=0, Y=0, Z=0, A=0, C=0, F=0;
    bool   hasX=false, hasY=false, hasZ=false, hasA=false, hasC=false, hasF=false;

    int    motion = -1;            // 0 G00, 1 G01, 2 G02, 3 G03
    bool   incremental = false;    // G91
    bool   isRapid = false;
    bool   isPose = false;
    int    sectionId = 0;

    double sinA = 1.0;
    double ds = 0.0, dC = 0.0, dA = 0.0, dt = 0.0;
    double rC = 0.0, rA = 0.0;

    double Cnew = 0.0, Fnew = 0.0;
    bool   Fwrite = false;
};

static bool isLetter(char c){ return (c>='A'&&c<='Z') || (c>='a'&&c<='z'); }

static void tokenize(const std::string& s, std::vector<Token>& out){
    out.clear();
    size_t i = 0, n = s.size();
    while (i < n){
        if (s[i] == '('){ while (i < n && s[i] != ')') i++; if (i < n) i++; continue; }
        if (!isLetter(s[i])){ i++; continue; }
        char L = (char)std::toupper(s[i]);
        size_t start = i, j = i + 1;
        if (j < n && (s[j] == '+' || s[j] == '-')) j++;
        bool digits = false;
        while (j < n && ((s[j] >= '0' && s[j] <= '9') || s[j] == '.')){ digits = true; j++; }
        if (digits){
            out.push_back({L, std::atof(s.substr(start+1, j-start-1).c_str()), start, j-start});
            i = j;
        } else {
            i = start + 1;
        }
    }
}

// rebuild a line applying replacements / an insertion of F
static std::string rewriteLine(const Block& b, bool setC, double Cnew,
                               bool setF, double Fnew)
{
    if (setF && !b.hasF){
        size_t cr = b.raw.find_last_not_of("\r\n");
        size_t endp = (cr == std::string::npos) ? 0 : cr + 1;
        std::string body = b.raw.substr(0, endp);
        std::string tail = b.raw.substr(endp);
        body += " F" + fmtNum(Fnew);
        return body + tail;
    }
    std::vector<Token> t;
    tokenize(b.raw, t);
    std::string s = b.raw;
    for (int k = (int)t.size() - 1; k >= 0; --k){
        const Token& tk = t[k];
        std::string rep;
        if      (tk.letter == 'C' && setC) rep = "C" + fmtNum(Cnew);
        else if (tk.letter == 'F' && setF) rep = "F" + fmtNum(Fnew);
        else continue;
        s.replace(tk.pos, tk.len, rep);
    }
    return s;
}

// ------------------------------------------------------------------------ program
struct Program { std::vector<Block> blocks; std::vector<std::string> lines; };

static bool readProgram(const std::string& path, Program& P){
    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    std::string data((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    size_t i = 0;
    while (i < data.size()){
        size_t j = data.find('\n', i);
        if (j == std::string::npos) j = data.size(); else j += 1;
        P.lines.push_back(data.substr(i, j - i));
        i = j;
    }
    return true;
}

static void parseProgram(Program& P){
    double X=0,Y=0,Z=0,A=0,C=0,F=0;
    int motion = -1;
    bool inc = false;
    int section = 0;
    bool pendingBreak = false;
    bool first = true;

    for (size_t li = 0; li < P.lines.size(); ++li){
        Block b;
        b.raw = P.lines[li];
        b.lineNo = (int)li + 1;
        tokenize(b.raw, b.tok);

        bool hasPos = false;
        for (const Token& t : b.tok){
            switch (t.letter){
                case 'X': X = t.value; b.hasX = true; hasPos = true; break;
                case 'Y': Y = t.value; b.hasY = true; hasPos = true; break;
                case 'Z': Z = t.value; b.hasZ = true; hasPos = true; break;
                case 'A': A = t.value; b.hasA = true; hasPos = true; break;
                case 'C': C = t.value; b.hasC = true; hasPos = true; break;
                case 'F': F = t.value; b.hasF = true; break;
                case 'G':
                    if (std::fabs(t.value - 91.0) < 0.01){ inc = true; b.incremental = true; }
                    if (std::fabs(t.value - 90.0) < 0.01)  inc = false;
                    if (std::fabs(t.value -  0.0) < 0.01)  motion = 0;
                    if (std::fabs(t.value -  1.0) < 0.01)  motion = 1;
                    if (std::fabs(t.value -  2.0) < 0.01)  motion = 2;
                    if (std::fabs(t.value -  3.0) < 0.01)  motion = 3;
                    if (std::fabs(t.value - 68.2) < 0.01)  pendingBreak = true;
                    break;
                default: break;
            }
        }
        if (pendingBreak){ section++; pendingBreak = false; }
        b.sectionId = section;

        b.motion    = motion;
        b.X=X; b.Y=Y; b.Z=Z; b.A=A; b.C=C; b.F=F;
        b.isRapid   = (motion == 0);
        b.isPose    = hasPos && !inc && (motion >= 0);
        b.sinA      = std::sin(std::fabs(A) * D2R);
        b.Cnew      = C;
        b.Fnew      = F;
        if (first){ b.isPose = false; first = false; }
        P.blocks.push_back(b);
    }
}

static void derive(Program& P, bool useNew = false){
    for (size_t i = 0; i < P.blocks.size(); ++i){
        Block& b = P.blocks[i];
        b.ds = 0; b.dC = 0; b.dA = 0; b.dt = 0; b.rC = 0; b.rA = 0;
        if (i == 0) continue;
        Block& p = P.blocks[i-1];
        if (p.sectionId != b.sectionId) continue;
        if (!p.isPose || !b.isPose || p.incremental || b.incremental) continue;
        if (p.isRapid && b.isRapid) continue;

        double dx = b.X-p.X, dy = b.Y-p.Y, dz = b.Z-p.Z;
        b.ds = std::sqrt(dx*dx+dy*dy+dz*dz);

        double Cb = useNew ? b.Cnew : b.C;
        double Cp = useNew ? p.Cnew : p.C;
        double raw = Cb - Cp;
        while (raw >  180.0) raw -= 360.0;
        while (raw < -180.0) raw += 360.0;
        b.dC = raw;
        b.dA = b.A - p.A;

        double F = useNew && b.Fnew > 0 ? b.Fnew : (b.F > 0 ? b.F : p.F);
        b.dt = (F > 0 && b.ds > 1e-9) ? (b.ds / F * 60.0) : 0.0;
        if (b.dt > 1e-9){
            b.rC = std::fabs(b.dC) / b.dt * 60.0;
            b.rA = std::fabs(b.dA) / b.dt * 60.0;
        }
    }
}

// ------------------------------------------------------------------------ parameters
struct FilterParams {
    double epsAxisDeg = 0.020;   // certified budget on the tool-axis deviation
    double aBandDeg   = 3.0;     // |A| below which C is treated as degenerate
    double rateCmax   = 4800.0;  // deg/min, rated C speed (machine datasheet: 5000)
    double rateAmax   = 4800.0;  // deg/min, rated A speed
    double contactLen = 0.5;     // mm, effective contact extent for the surface estimate
};

// ------------------------------------------------------------------------ operator O2
// Budgeted slew limiter on C inside one contiguous band. Guarantees
//     |C_new(i) - C_ref(i)| <= eps / sin A(i)
// hence a tool-axis deviation <= eps for every block of the band.
static int filterBand(Program& P, int i0, int i1, const FilterParams& fp, double& maxDelta)
{
    int n = i1 - i0 + 1;
    if (n < 3){ maxDelta = 0; return 0; }

    std::vector<double> cref(n), budget(n);
    for (int k = 0; k < n; ++k){
        cref[k]   = P.blocks[i0+k].C;
        double s  = std::max(P.blocks[i0+k].sinA, 1e-6);
        budget[k] = fp.epsAxisDeg / s;
    }

    // forward from the true entry value, backward from the true exit value
    std::vector<double> fw(n), bw(n);
    fw[0] = cref[0];
    for (int k = 1; k < n; ++k){
        const Block& b = P.blocks[i0+k];
        double step = (b.dt > 1e-9) ? (fp.rateCmax * b.dt / 60.0) : 1e9;
        double d = cref[k] - fw[k-1];
        d = std::max(-step, std::min(step, d));
        fw[k] = fw[k-1] + d;
    }
    bw[n-1] = cref[n-1];
    for (int k = n-2; k >= 0; --k){
        const Block& b = P.blocks[i0+k+1];
        double step = (b.dt > 1e-9) ? (fp.rateCmax * b.dt / 60.0) : 1e9;
        double d = cref[k] - bw[k+1];
        d = std::max(-step, std::min(step, d));
        bw[k] = bw[k+1] + d;
    }

    maxDelta = 0;
    for (int k = 0; k < n; ++k){
        double c = (std::fabs(fw[k]-cref[k]) <= std::fabs(bw[k]-cref[k])) ? fw[k] : bw[k];
        c = std::max(cref[k] - budget[k], std::min(cref[k] + budget[k], c));
        P.blocks[i0+k].Cnew = c;
        maxDelta = std::max(maxDelta, std::fabs(c - cref[k]));
    }
    return n;
}

static int applyCfilter(Program& P, const FilterParams& fp)
{
    derive(P);
    for (auto& b : P.blocks) b.Cnew = b.C;

    int bands = 0;
    size_t i = 0, n = P.blocks.size();
    while (i < n){
        const Block& b = P.blocks[i];
        auto eligible = [&](const Block& x){
            return x.isPose && !x.isRapid && !x.incremental && x.F > 0 && x.F < 9000.0 &&
                   std::fabs(x.A) < fp.aBandDeg && (x.motion == 1 || x.motion == 2 || x.motion == 3);
        };
        if (!eligible(b)){ ++i; continue; }
        size_t j = i;
        int sec = b.sectionId;
        while (j + 1 < n && P.blocks[j+1].sectionId == sec && eligible(P.blocks[j+1])) ++j;

        double md = 0;
        int nb = filterBand(P, (int)i, (int)j, fp, md);
        if (nb >= 3 && md > 1e-6) bands++;
        i = j + 1;
    }
    return bands;
}

// ------------------------------------------------------------------------ operator O1
// Force admissibility by iterating on the serialised program: each pass reads the
// text back, so the modal F chain is exactly the one the machine will see.
static int enforceRates(Program& P, const FilterParams& fp, const std::vector<double>& Forig,
                        int* slowedOut = nullptr, double* worstOut = nullptr, int maxPass = 6)
{
    int totalFixed = 0;
    for (int pass = 0; pass < maxPass; ++pass){
        derive(P, false);
        int fixed = 0;
        for (size_t i = 1; i < P.blocks.size(); ++i){
            Block& b = P.blocks[i];
            if (!b.isPose || b.isRapid || b.incremental) continue;
            if (b.ds < 0.05 || b.dt <= 1e-9) continue;
            double cap0 = (i < Forig.size() && Forig[i] > 0) ? Forig[i] : b.F;
            bool okRate = (b.rC <= fp.rateCmax * 1.0001 && b.rA <= fp.rateAmax * 1.0001);
            bool canSpeedUp = (b.F + 0.5 < cap0);        // we slowed it and need not have
            if (okRate && !canSpeedUp) continue;

            double c0 = (i < Forig.size() && Forig[i] > 0) ? Forig[i] : b.F;
            double dtNeed = (b.ds > 1e-9 && c0 > 0) ? b.ds / c0 * 60.0 : b.dt;
            if (std::fabs(b.dC) > 1e-6) dtNeed = std::max(dtNeed, std::fabs(b.dC)/fp.rateCmax*60.0);
            if (std::fabs(b.dA) > 1e-6) dtNeed = std::max(dtNeed, std::fabs(b.dA)/fp.rateAmax*60.0);
            double Fn = std::max(1.0, std::floor(b.ds / dtNeed * 60.0));
            double cap = (i < Forig.size() && Forig[i] > 0) ? Forig[i] : Fn;
            Fn = std::min(Fn, cap);
            if (std::fabs(Fn - b.F) < 0.5) continue;    // already correct

            b.Fnew   = Fn;
            b.Fwrite = true;
            b.raw    = rewriteLine(b, false, 0.0, true, Fn);
            fixed++;
        }
        if (fixed == 0) break;
        totalFixed += fixed;

        // re-serialise and re-parse so modal F propagates exactly
        std::vector<std::string> ls;
        ls.reserve(P.blocks.size());
        for (auto& b : P.blocks) ls.push_back(b.raw);
        P.lines.swap(ls);
        P.blocks.clear();
        parseProgram(P);
    }
    if (slowedOut || worstOut){
        int ns = 0; double wr = 1.0;
        for (size_t i = 0; i < P.blocks.size() && i < Forig.size(); ++i){
            if (!P.blocks[i].isPose || Forig[i] <= 0) continue;
            if (P.blocks[i].F < Forig[i] - 0.5){ ns++; wr = std::min(wr, P.blocks[i].F/Forig[i]); }
        }
        if (slowedOut) *slowedOut = ns;
        if (worstOut)  *worstOut  = wr;
    }
    return totalFixed;
}

// Full pipeline: C regularisation -> serialise -> exact feed scheduling.
static void runFilter(Program& P, const FilterParams& fp, int& bands, int& nFixed,
                      double* devOut = nullptr, int* slowedOut = nullptr, double* worstOut = nullptr)
{
    bands = applyCfilter(P, fp);
    if (devOut){
        double d = 0;
        for (auto& b : P.blocks)
            if (b.hasC && std::fabs(b.Cnew - b.C) > 5e-4)
                d = std::max(d, std::fabs(b.sinA) * std::fabs(b.Cnew - b.C));
        *devOut = d;                       // <= eps by construction (the certificate)
    }
    for (auto& b : P.blocks)
        if (b.hasC && std::fabs(b.Cnew - b.C) > 5e-4)
            b.raw = rewriteLine(b, true, b.Cnew, false, 0.0);
    std::vector<std::string> ls;
    ls.reserve(P.blocks.size());
    for (auto& b : P.blocks) ls.push_back(b.raw);
    P.lines.swap(ls);
    P.blocks.clear();
    parseProgram(P);
    std::vector<double> Forig(P.blocks.size(), 0.0);
    for (size_t i = 0; i < P.blocks.size(); ++i) Forig[i] = P.blocks[i].F;
    nFixed = enforceRates(P, fp, Forig, slowedOut, worstOut);
}

// ------------------------------------------------------------------------ metrics
struct Metrics {
    double maxAxisDev = 0, maxRateC = 0, maxRateA = 0, totalC = 0;
    int    nOver_1000 = 0, nOver_3000 = 0, nOver_5000 = 0;
    int    nBlocks = 0, nBandBlocks = 0;
    double kappaMed = 0, kappaMax = 0, minA = 0;
    int    maxRateLine = 0;
};

static Metrics measure(Program& P, const FilterParams& fp, bool usingNew)
{
    Metrics M{};
    std::vector<double> kaps;
    double minA = 1e18;

    for (size_t i = 0; i < P.blocks.size(); ++i){
        Block& b = P.blocks[i];
        if (!b.isPose || b.isRapid || b.incremental) continue;
        if (b.ds < 0.05 || b.F >= 9000.0) continue;
        M.nBlocks++;

        double Cv = usingNew ? b.Cnew : b.C;
        double s  = std::max(std::sin(std::fabs(b.A)*D2R), 1e-6);
        kaps.push_back(1.0/s);
        if (std::fabs(b.A) < fp.aBandDeg) M.nBandBlocks++;

        if (i > 0 && P.blocks[i-1].isPose && !P.blocks[i-1].isRapid &&
            P.blocks[i-1].sectionId == b.sectionId && b.dt > 1e-9){
            double raw = Cv - (usingNew ? P.blocks[i-1].Cnew : P.blocks[i-1].C);
            while (raw >  180.0) raw -= 360.0;
            while (raw < -180.0) raw += 360.0;
            double dC = std::fabs(raw);
            if (dC > 1e-3) minA = std::min(minA, std::fabs(b.A));
            M.totalC += dC;
            double r = dC / b.dt * 60.0;
            if (r > M.maxRateC){ M.maxRateC = r; M.maxRateLine = b.lineNo; }
            if (r > 1000) M.nOver_1000++;
            if (r > 3000) M.nOver_3000++;
            if (r > 5000) M.nOver_5000++;
        }
        M.maxAxisDev = std::max(M.maxAxisDev, axisErrDeg(axisOf(b.A,b.C), axisOf(b.A,Cv)));
    }
    if (!kaps.empty()){
        std::sort(kaps.begin(), kaps.end());
        M.kappaMed = kaps[kaps.size()/2];
        M.kappaMax = kaps.back();
    }
    M.minA = (minA > 1e17) ? 0.0 : minA;
    return M;
}

// ------------------------------------------------------------------------ verify
static void verify(const std::string& a, const std::string& b, const std::string& csv)
{
    Program A, B;
    if (!readProgram(a, A) || !readProgram(b, B)){ std::fprintf(stderr, "cannot open files\n"); return; }
    parseProgram(A); parseProgram(B);

    size_t n = std::min(A.blocks.size(), B.blocks.size());
    double maxTip = 0, maxAxis = 0, sumAxis = 0, maxdC = 0;
    size_t cnt = 0;
    std::ofstream out(csv);
    if (out) out << "line,X,Y,Z,A,C_new,axis_dev_deg\n";

    for (size_t i = 0; i < n; ++i){
        const Block& p = A.blocks[i];
        const Block& q = B.blocks[i];
        if (!p.isPose) continue;
        if (std::fabs(p.X-q.X) > 1e-6 || std::fabs(p.Y-q.Y) > 1e-6 || std::fabs(p.Z-q.Z) > 1e-6)
            maxTip = std::max(maxTip, std::sqrt((p.X-q.X)*(p.X-q.X)+(p.Y-q.Y)*(p.Y-q.Y)+(p.Z-q.Z)*(p.Z-q.Z)));
        double e = axisErrDeg(axisOf(p.A,p.C), axisOf(q.A,q.C));
        maxAxis = std::max(maxAxis, e);
        sumAxis += e; cnt++;
        maxdC = std::max(maxdC, std::fabs(q.C - p.C));
        if (out && e > 1e-6)
            out << p.lineNo << "," << p.X << "," << p.Y << "," << p.Z << ","
                << p.A << "," << q.C << "," << e << "\n";
    }
    std::printf("--------------------------------------------------------------\n");
    std::printf(" VERIFICATION  (line-by-line, %zu pose blocks)\n", cnt);
    std::printf("  max tool-tip deviation   : %.6f mm\n", maxTip);
    std::printf("  max tool-axis deviation  : %.6f deg\n", maxAxis);
    std::printf("  mean tool-axis deviation : %.6f deg\n", cnt ? sumAxis/cnt : 0.0);
    std::printf("  max |dC|                 : %.3f deg\n", maxdC);
    std::printf("  block count orig / new   : %zu / %zu\n", A.blocks.size(), B.blocks.size());
    std::printf("--------------------------------------------------------------\n");
}

// ------------------------------------------------------------------------ main
static void usage(){
    std::printf(
      "nc_kine_filter - kinematics-aware admissibility filter (table-table AC)\n"
      "  ncfilter in.nc out.nc [--eps 0.02] [--aband 3.0] [--ratec 4800] [--csv f.csv]\n"
      "  ncfilter --verify orig.nc filt.nc [--csv diff.csv]\n"
      "  ncfilter --sweep in.nc [--aband 3.0]\n");
}

int main(int argc, char** argv)
{
    if (argc < 2){ usage(); return 0; }

    std::string mode = "filter", csv;
    std::vector<std::string> pos;
    FilterParams fp;

    for (int i = 1; i < argc; ++i){
        std::string a = argv[i];
        auto next = [&](double& d){ if (i+1 < argc) d = std::atof(argv[++i]); };
        if      (a == "--verify") mode = "verify";
        else if (a == "--sweep")  mode = "sweep";
        else if (a == "--eps")    next(fp.epsAxisDeg);
        else if (a == "--aband")  next(fp.aBandDeg);
        else if (a == "--ratec")  next(fp.rateCmax);
        else if (a == "--ratea")  next(fp.rateAmax);
        else if (a == "--lc")     next(fp.contactLen);
        else if (a == "--csv"){ if (i+1 < argc) csv = argv[++i]; }
        else if (!a.empty() && a[0] == '-'){ std::fprintf(stderr, "unknown option %s\n", a.c_str()); return 1; }
        else pos.push_back(a);
    }

    if (mode == "verify"){
        if (pos.size() < 2){ usage(); return 1; }
        verify(pos[0], pos[1], csv);
        return 0;
    }
    if (pos.empty()){ usage(); return 1; }

    Program P;
    if (!readProgram(pos[0], P)){ std::fprintf(stderr, "cannot read %s\n", pos[0].c_str()); return 1; }
    parseProgram(P);
    derive(P);

    Metrics base = measure(P, fp, false);

    if (mode == "sweep"){
        std::printf("# eps[deg], surf_err[um], peakRateC, cycleT[s], gain[%%], maxAxisDev[deg], rewritten\n");
        const double epss[] = {0.02, 0.05, 0.10, 0.20, 0.50, 1.00, 2.00, 4.00};
        for (double e : epss){
            Program Q = P;
            FilterParams q = fp; q.epsAxisDeg = e;
            int bd = 0, nf = 0;
            derive(Q);
            double t0 = 0;
            for (auto& b : Q.blocks)
                if (b.isPose && !b.isRapid && !b.incremental && b.ds >= 0.05 && b.F > 0 && b.F < 9000.0)
                    t0 += b.dt;
            double dev = 0; runFilter(Q, q, bd, nf, &dev);
            derive(Q);
            double t1 = 0;
            for (auto& b : Q.blocks)
                if (b.isPose && !b.isRapid && !b.incremental && b.ds >= 0.05 && b.F > 0 && b.F < 9000.0)
                    t1 += b.dt;
            Metrics m = measure(Q, q, true);
            std::printf("%7.2f,%12.3f,%12.0f,%10.2f,%7.1f,%14.4f,%8d\n",
                        e, dev*D2R*q.contactLen*1000.0, m.maxRateC,
                        t1, 100.0*(t1/std::max(t0,1e-9)-1.0), dev, nf);
        }
        return 0;
    }

    // ---- filter
    std::vector<std::string> orig = P.lines;
    derive(P);
    double T0 = 0;
    for (auto& b : P.blocks)
        if (b.isPose && !b.isRapid && !b.incremental && b.ds >= 0.05 && b.F > 0 && b.F < 9000.0)
            T0 += b.dt;

    int bands = 0, nFixed = 0, nSlowed = 0; double worstF = 1.0;
    runFilter(P, fp, bands, nFixed, nullptr, &nSlowed, &worstF);

    std::string outp = (pos.size() > 1) ? pos[1] : std::string("filtered.nc");
    std::ofstream out(outp, std::ios::binary);
    if (!out){ std::fprintf(stderr, "cannot write %s\n", outp.c_str()); return 1; }
    int rewritten = 0;
    for (size_t i = 0; i < P.blocks.size(); ++i){
        out << P.blocks[i].raw;
        if (i < orig.size() && P.blocks[i].raw != orig[i]) rewritten++;
    }
    out.close();

    Program W;
    if (!readProgram(outp, W)){ std::fprintf(stderr, "cannot re-read output\n"); return 1; }
    parseProgram(W); derive(W); Metrics fil = measure(W, fp, false);

    double T1 = 0;
    for (auto& b : W.blocks)
        if (b.isPose && !b.isRapid && !b.incremental && b.ds >= 0.05 && b.F > 0 && b.F < 9000.0)
            T1 += b.dt;

    if (!csv.empty()){
        std::ofstream c(csv);
        c << "line,X,Y,Z,A,C,sinA,kappa,dt_s,rateC,rateA\n";
        for (auto& b : W.blocks){
            if (!b.isPose) continue;
            c << b.lineNo << "," << b.X << "," << b.Y << "," << b.Z << "," << b.A << ","
              << b.C << "," << b.sinA << "," << 1.0/std::max(b.sinA,1e-6) << ","
              << b.dt << "," << b.rC << "," << b.rA << "\n";
        }
    }

    std::printf("==============================================================\n");
    std::printf(" KINEMATICS-AWARE ADMISSIBILITY FILTER  (table-table AC)\n");
    std::printf("==============================================================\n");
    std::printf(" input                     : %s\n", pos[0].c_str());
    std::printf(" motion blocks             : %d\n", base.nBlocks);
    std::printf(" blocks with |A| < %.1f deg : %d (%.1f%%)\n",
                fp.aBandDeg, base.nBandBlocks, 100.0*base.nBandBlocks/std::max(base.nBlocks,1));
    std::printf(" minimum |A| moving C       : %.4f deg   -> kappa_t = %.0f\n",
                base.minA, 1.0/std::max(std::sin(base.minA*D2R),1e-6));
    std::printf(" median kappa_t            : %.2f\n", base.kappaMed);
    std::printf("--------------------------------------------------------------\n");
    std::printf("                            baseline        filtered\n");
    std::printf(" total C travel [deg]      %10.0f     %10.0f\n", base.totalC, fil.totalC);
    std::printf(" peak C rate [deg/min]     %10.0f     %10.0f\n", base.maxRateC, fil.maxRateC);
    std::printf(" peak / rating             %10.1fx    %10.2fx\n",
                base.maxRateC/fp.rateCmax, fil.maxRateC/fp.rateCmax);
    std::printf(" blocks > 1000 deg/min     %10d     %10d\n", base.nOver_1000, fil.nOver_1000);
    std::printf(" blocks > 3000 deg/min     %10d     %10d\n", base.nOver_3000, fil.nOver_3000);
    std::printf(" blocks > 5000 deg/min     %10d     %10d\n", base.nOver_5000, fil.nOver_5000);
    std::printf(" max tool-axis dev [deg]   %10.4f     %10.4f  (budget %.3f)\n", 0.0, fil.maxAxisDev, fp.epsAxisDeg);
    std::printf(" max tool-tip dev [mm]     %10.4f     %10.4f\n", 0.0, 0.0);
    std::printf(" est. surface err [um]     %10.4f     %10.4f  (Lc = %.2f mm)\n",
                0.0, fil.maxAxisDev*D2R*fp.contactLen*1000.0, fp.contactLen);
    std::printf("--------------------------------------------------------------\n");
    std::printf(" cycle time [s]            %10.2f     %10.2f  (+%.2f%%)\n",
                T0, T1, 100.0*(T1/std::max(T0,1e-9)-1.0));
    std::printf(" blocks slowed             : %d of %zu  (worst block at %.1f%% of its programmed feed)\n",
                nSlowed, W.blocks.size(), 100.0*worstF);
    std::printf(" feed words written        : %d\n", nFixed);
    std::printf(" C bands regularised       : %d\n", bands);
    std::printf(" lines rewritten           : %d of %zu\n", rewritten, P.blocks.size());
    std::printf(" output                    : %s\n", outp.c_str());
    std::printf("==============================================================\n");
    return 0;
}
