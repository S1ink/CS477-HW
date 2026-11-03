// Compile with: g++ -std=c++20 -O2 -Isystem gradesc.cpp -o gradesc
#include <eigen3/Eigen/Core>

#include <limits>
#include <vector>
#include <iomanip>
#include <iostream>


template<typename T>
constexpr T TOLERANCE = T(1e-10);

template<typename T>
using Vec2 = Eigen::Vector2<T>;

template<typename T>
using Mat2 = Eigen::Matrix2<T>;


template<typename T>
T f(const Vec2<T>& x)
{
    return (x[0] * x[0] * x[0] / T(3)) + (x[1] * x[1] * x[0]) - (x[0] * 3);
}

template<typename T>
Vec2<T> gradF(const Vec2<T>& x)
{
    return Vec2<T>{
        x[0] * x[0] + x[1] * x[1] - 3,
        T(2) * x[0] * x[1]
    };
}


template<
    typename T,
    bool Inverse = false,
    size_t MaxIterations = 1000,
    T Tolerance = TOLERANCE<T>,
    T Alpha = 0.3,
    T Beta = 0.5>
Vec2<T> steepestTraversal(const Vec2<T>& x0)
{
    constexpr T DIR = Inverse ? T(-1) : T(1);

    Vec2<T> u, x = x0;
    for (size_t i = 0; i < MaxIterations; i++)
    {
        u = DIR * gradF<T>(x);
        if (u.norm() < Tolerance)
        {
            return x;
        }
        // backtracking method
        T t = 1;
        while (DIR * f<T>(x - t * u) >
            DIR * (f<T>(x) - Alpha * t * gradF<T>(x).dot(u)))
        {
            t *= Beta;
        }
        x -= t * u;
        if (x.norm() > 1e7)
        {
            return Vec2<T>::Constant(std::numeric_limits<T>::infinity());
        }
    }
    return x;
}

template<
    typename T,
    size_t MaxIterations = 1000,
    T Tolerance = TOLERANCE<T>,
    T Alpha = 0.3,
    T Beta = 0.5>
inline Vec2<T> steepestDescent(const Vec2<T>& x0)
{
    return steepestTraversal<T, false, MaxIterations, Tolerance, Alpha, Beta>(x0);
}
template<
    typename T,
    size_t MaxIterations = 1000,
    T Tolerance = TOLERANCE<T>,
    T Alpha = 0.3,
    T Beta = 0.5>
inline Vec2<T> steepestAscent(const Vec2<T>& x0)
{
    return steepestTraversal<T, true, MaxIterations, Tolerance, Alpha, Beta>(x0);
}


int main(int argc, char** argv)
{
    using Vec2d = Vec2<double>;
    const std::vector<Vec2d> start{
        Vec2d{0., 0.},
        Vec2d{1., 0.},
        Vec2d{-1., 0.},
        Vec2d{0., 1.},
        Vec2d{0., -1.},
        Vec2d{1., 1.},
        Vec2d{1., -1.},
        Vec2d{-1., 1.},
        Vec2d{-1., -1.}
    };

    std::cout << std::setprecision(10) << std::endl;

    Vec2d min, max;
    for (const auto& s : start)
    {
        min = steepestDescent(s);
        max = steepestAscent(s);

        std::cout
            << "Starting from (x1=" << s[0] << ", x2=" << s[1] << "):"
            << "\n\tMin: f(x1=" << min[0] << ", x2=" << min[1] << ") = " << f(min)
            << "\n\tMax: f(x1=" << max[0] << ", x2=" << max[1] << ") = " << f(max)
            << std::endl;
    }
}
