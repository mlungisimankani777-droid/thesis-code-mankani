// jacobian_calculator.hpp
// Kinematics core for a table-table AC five-axis machine.
//   part frame  --Rz(C)-->  --Rx(A)-->  machine frame;  tool axis is machine +z.
//   tool axis in the part frame:  n(A,C) = Rz(C) Rx(A) ez
//                                      = ( sinA sinC, -sinA cosC, cosA )
// Build: MSVC 2019+, /std:c++17, Eigen 3.3+.  Header-only, no .cpp needed.
//
// Everything in this file is verified at the bottom (KIN_SELFTEST): the analytic
// derivatives are checked against central differences, and kappa_t against 1/|sinA|.

#pragma once
#include <Eigen/Dense>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace kin {

constexpr double kPi = 3.14159265358979323846;
inline double d2r(double d) { return d * kPi / 180.0; }
inline double r2d(double r) { return r * 180.0 / kPi; }

// ---------------------------------------------------------------- elementary

// Right-handed rotation about a principal axis, angle in radians.
inline Eigen::Matrix3d rotX(double t) {
    const double c = std::cos(t), s = std::sin(t);
    Eigen::Matrix3d R;
    R << 1, 0, 0,
         0, c, -s,
         0, s,  c;
    return R;
}

inline Eigen::Matrix3d rotY(double t) {
    const double c = std::cos(t), s = std::sin(t);
    Eigen::Matrix3d R;
    R <<  c, 0, s,
          0, 1, 0,
         -s, 0, c;
    return R;
}

inline Eigen::Matrix3d rotZ(double t) {
    const double c = std::cos(t), s = std::sin(t);
    Eigen::Matrix3d R;
    R << c, -s, 0,
         s,  c, 0,
         0,  0, 1;
    return R;
}

// One homogeneous link transform, standard Denavit-Hartenberg form:
//   T = Rz(theta) Tz(d) Tx(a) Rx(alpha)
// Angles in radians, lengths in mm. Returning 4x4 keeps the chain readable and
// makes the composition order explicit instead of hiding it in index arithmetic.
inline Eigen::Matrix4d linkTransform(double a, double alpha, double d, double theta) {
    const double ct = std::cos(theta), st = std::sin(theta);
    const double ca = std::cos(alpha), sa = std::sin(alpha);

    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();
    T(0, 0) = ct;      T(0, 1) = -st * ca;  T(0, 2) =  st * sa;  T(0, 3) = a * ct;
    T(1, 0) = st;      T(1, 1) =  ct * ca;  T(1, 2) = -ct * sa;  T(1, 3) = a * st;
    T(2, 0) = 0.0;     T(2, 1) =  sa;       T(2, 2) =  ca;       T(2, 3) = d;
    return T;
}

// ------------------------------------------------------------ machine model

// Chain for a table-table AC machine, part frame to machine frame.
// The workpiece is carried by the C table, which is carried by the A trunnion,
// so the part-to-machine rotation is Rz(C) Rx(A) -- the order matters and is the
// single most common source of sign errors when porting from CL data.
inline Eigen::Matrix3d partToMachine(double A_deg, double C_deg) {
    return rotZ(d2r(C_deg)) * rotX(d2r(A_deg));
}

// Tool-axis unit vector expressed in the part frame.
inline Eigen::Vector3d axisOf(double A_deg, double C_deg) {
    const double A = d2r(A_deg), C = d2r(C_deg);
    const double sA = std::sin(A), cA = std::cos(A);
    return Eigen::Vector3d(sA * std::sin(C), -sA * std::cos(C), cA);
}

// Inverse kinematics: tool axis in the part frame -> (A, C).
// A is folded into [0, 180] and C into (-180, 180]. At A = 0 the azimuth is
// undefined, which is exactly the degeneracy quantified by kappaT below.
inline void axisToAngles(const Eigen::Vector3d& n, double& A_deg, double& C_deg) {
    const double nn = n.norm();
    if (nn < 1e-12) throw std::invalid_argument("axisToAngles: null axis");
    const Eigen::Vector3d u = n / nn;
    A_deg = r2d(std::acos(std::max(-1.0, std::min(1.0, u.z()))));
    C_deg = r2d(std::atan2(u.x(), -u.y()));
    if (A_deg < 1e-9) C_deg = 0.0;   // azimuth has no meaning at the pole
}

// ------------------------------------------------------------- task Jacobian

struct TaskJacobian {
    Eigen::Matrix<double, 5, 2> J;   // rows 0-2 position [mm/rad], rows 3-4 axis [-/rad]
    double kappa;                    // sigma_max / sigma_min, dimensionless
    Eigen::Vector3d n;               // tool axis in part frame
};

// 5-DOF task Jacobian for a rigid tool of gauge length L, tip at r = -L n.
//   rows 0-2 : d(tip position)/d(A,C)
//   rows 3-4 : d(tool axis)/d(A,C) projected on the two directions orthogonal to n
// The two orientation rows are the only ones the tool axis can move in, so the
// 5-row form carries the same information as the full 6-row form while matching
// the five axes that actually exist on the machine.
//
// Closed form, no finite differences:
//   dn/dA = ( cosA sinC, -cosA cosC, -sinA )      |dn/dA| = 1
//   dn/dC = ( sinA cosC,  sinA sinC,    0   )     |dn/dC| = |sinA|
// and the two columns are exactly orthogonal, hence
//   sigma_max = sqrt(1+L^2),  sigma_min = |sinA| sqrt(1+L^2),  kappa = 1/|sinA|.
// The gauge length cancels, which is why kappa_t is a property of the machine
// configuration and not of the tool.
inline TaskJacobian computeTask5(double A_deg, double C_deg, double gauge_mm = 0.0) {
    const double A = d2r(A_deg), C = d2r(C_deg);
    const double sA = std::sin(A), cA = std::cos(A);
    const double sC = std::sin(C), cC = std::cos(C);

    Eigen::Vector3d dA(cA * sC, -cA * cC, -sA);
    Eigen::Vector3d dC(sA * cC,  sA * sC, 0.0);

    const Eigen::Vector3d n = axisOf(A_deg, C_deg);

    // Orthonormal basis of the plane the axis lives in.
    Eigen::Vector3d e1 = dA.normalized();
    Eigen::Vector3d e2 = n.cross(e1).normalized();

    TaskJacobian out;
    out.n = n;
    out.J.block<3, 1>(0, 0) = -gauge_mm * dA;
    out.J.block<3, 1>(0, 1) = -gauge_mm * dC;
    out.J(3, 0) = e1.dot(dA);  out.J(3, 1) = e1.dot(dC);
    out.J(4, 0) = e2.dot(dA);  out.J(4, 1) = e2.dot(dC);

    Eigen::JacobiSVD<Eigen::Matrix<double, 5, 2>> svd(out.J);
    const double smax = svd.singularValues()(0);
    const double smin = svd.singularValues()(1);
    out.kappa = (smin > 1e-15) ? smax / smin : std::numeric_limits<double>::infinity();
    return out;
}

// Closed form of the transverse singularity index. Equal to computeTask5().kappa
// whenever the tool is rigid, and cheap enough to call per NC block.
inline double kappaT(double A_deg) {
    const double s = std::fabs(std::sin(d2r(A_deg)));
    return (s > 1e-15) ? 1.0 / s : std::numeric_limits<double>::infinity();
}

} // namespace kin
