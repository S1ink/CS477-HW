// Compile with: g++ -std=c++20 -O2 -Isystem pencil.cpp -o pencil
// Eigen is a header-only linear algebra library: https://gitlab.com/libeigen/eigen
#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Geometry>

#include <cmath>
#include <cstdio>
#include <vector>
#include <cstdint>
#include <numbers>


#define PI std::numbers::pi

using FloatT = double;
using Quat = Eigen::Quaternion<FloatT>;
using Vec3 = Eigen::Vector3<FloatT>;
using Mat3 = Eigen::Matrix3<FloatT>;

struct Sample
{
    FloatT t;   // relative time
    Vec3 p;     // position
    Vec3 v;     // velocity
    Vec3 w;     // angular velocity in the body frame
};


constexpr FloatT dt = 1e-5;
constexpr FloatT m = 1.;
constexpr FloatT r = 0.5;
constexpr FloatT h1 = 3.;
constexpr FloatT h2 = 0.5;
constexpr FloatT t1 = 0.4;
constexpr FloatT t2 = 0.8;
constexpr FloatT h =
    (6 * h1 * h1 + 12 * h1 * h2 + 3 * h2 * h2) / (12 * h1 + 4 * h2);
constexpr FloatT l = (h1 / 2) + h2 - h;
constexpr FloatT m1 = h1 / (h1 + h2 / 3);
constexpr FloatT m2 = (h2 / 3) / (h1 + h2 / 3);
constexpr FloatT Q11 =
    (m / (h1 + h2 / 3)) *
    (h1 * ((3 * r * r + h1 * h1) / 12 + l * l) +
        (h2 / 3) * ((3. / 5) * ((r * r / 4) + h2 * h2) + h * h));
constexpr FloatT Q22 = Q11;
constexpr FloatT Q33 = (r * r) * ((m1 / 2) + (m2 * 3. / 10));


template<FloatT Sample_Rate = 0.1>
void tumble(
    const Vec3& p_,
    const Quat& q_,
    const Vec3& v_,
    const Vec3& w_,
    FloatT T_,
    std::vector<Sample>& samples)
{
    const Vec3 g{0., 0., -9.8};
    const FloatT dt_ = dt * ((T_ < 0.) ? -1. : +1.);
    const size_t n_steps = std::lround(std::abs(T_) / dt);
    const size_t sample_steps = std::lround(Sample_Rate / dt);

    const Mat3 Q = Vec3{Q11, Q22, Q33}.asDiagonal();
    const Mat3 Q_inv = Q.inverse();

    Vec3 v = v_;
    Vec3 w_body = w_;
    Quat q = q_;

    auto record = [&](size_t i)
    {
        const FloatT t = i * dt_;
        const Vec3 p = p_ + v_ * t + 0.5 * g * t * t;
        samples.push_back({t, p, v, w_body});
    };

    record(0);
    for (size_t i = 1; i <= n_steps; i++)
    {
        const Vec3 w_world = q * w_body;    // Lq(v) = (q0^2 - |q|^2)v + 2(q*v)q + 2(q0)(q x v)
        const FloatT w_mag = w_world.norm();
        const Vec3 w_axis = w_world / w_mag;
        const FloatT dphi = w_mag * dt_;

        Quat dq;
        dq.w() = std::cos(dphi / 2);
        dq.vec() = std::sin(dphi / 2) * w_axis;
        q = dq * q;
        q.normalize();

        v += g * dt_;
        w_body -= dt_ * (Q_inv * w_body.cross(Q * w_body));

        if (i % sample_steps == 0)
        {
            record(i);
        }
    }
}

inline void printRow(const char* label, const Sample& s)
{
    std::printf(
        "%-5s(%9.6f, %9.6f, %9.6f)  "
        "(%9.6f, %9.6f, %9.6f)  "
        "(%9.6f, %9.6f, %9.6f)\n",
        label,
        s.p.x(), s.p.y(), s.p.z(),
        s.v.x(), s.v.y(), s.v.z(),
        s.w.x(), s.w.y(), s.w.z()
    );
}


int main(int argc, char** argv)
{
    const Vec3 p1 = Vec3{std::cos(PI / 3), 0., std::sin(PI / 3)} * h;
    const Quat q1 = Quat{std::cos(PI / 12), 0., std::sin(PI / 12), 0.};
    const Vec3 v1 = Vec3{std::cos(PI / 6), 0., std::sin(PI / 6)} * -5;
    const Vec3 w1 = Vec3{1., 5., 0.5};
    const Vec3 v1p = Vec3{-1.80954, -0.546988, 1.2076};
    const Vec3 w1p = Vec3{0.09957, -0.04174, 0.5};

    std::vector<Sample> before, after;
    tumble(p1, q1, v1, w1, 0. - t1, before);
    tumble(p1, q1, v1p, w1p, t2 - t1, after);

    std::printf(
        "%-5s%-35s%-35s%s\n",
        "t",
        "position",
        "velocity",
        "angular velocity"
    );
    for (size_t i = before.size(); i-- > 0;)
    {
        char label[16];
        std::snprintf(
            label,
            sizeof(label),
            i == 0 ? "%.1f-" : "%.1f",
            t1 + before[i].t
        );
        printRow(label, before[i]);
    }
    for (size_t i = 0; i < after.size(); i++)
    {
        char label[16];
        std::snprintf(
            label,
            sizeof(label),
            i == 0 ? "%.1f+" : "%.1f",
            t1 + after[i].t
        );
        printRow(label, after[i]);
    }
}
