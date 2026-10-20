#include <bit>
#include <array>
#include <cmath>
#include <limits>
#include <vector>
#include <numbers>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <algorithm>
#include <type_traits>


template<typename T>
using PolyCoeffs = std::vector<std::complex<T>>;
template<typename T>
using PolyEvaluation = std::array<std::complex<T>, 2>;


// 1 ---------------------------------------------------------------------------
template<typename T>
void evalPoly(
    size_t n,                   // n is the degree of the polynomial - ie. there are n+1 coeffs
    const PolyCoeffs<T>& a,
    const std::complex<T>& t,
    PolyEvaluation<T>& v)
{
    v[0] = 0;
    v[1] = 0;
    if (n + 1 != a.size())
    {
        return;
    }

    v[0] = a[0];
    v[1] = (n > 0) ? v[0] : 0;
    for (size_t i = 1; i < n; i++)
    {
        v[0] = a[i] + v[0] * t;
        v[1] = v[0] + v[1] * t;
    }
    v[0] = a.back() + v[0] * t;
}

template<typename T>
inline void evalPoly(
    const PolyCoeffs<T>& a,
    const std::complex<T>& t,
    PolyEvaluation<T>& v)
{
    evalPoly(a.size() - 1, a, t, v);
}

void testEvalPoly()
{
    using namespace std::complex_literals;

    // const PolyCoeffs<double> test{{1, 2, 1}};
    const PolyCoeffs<double> a{
        {1, 0, -170, 0, 7392, 0, -39712, 0, 51200}
    };
    PolyEvaluation<double> v;

    // evalPoly<double>(test, 7, v);
    // std::cout << v[0] << ", " << v[1] << std::endl;

    evalPoly<double>(a, 1.414214, v);
    std::cout << v[0] << ", " << v[1] << std::endl;

    evalPoly<double>(a, 1. + 2i, v);
    std::cout << v[0] << ", " << v[1] << std::endl;
}


// 2 ---------------------------------------------------------------------------
template<typename T, bool Inverse>
void recurseDFT(
    size_t n,
    size_t stride,
    const std::complex<T>* in,
    std::complex<T>* out,
    const std::complex<T>* in_bound)
{
    if (n == 1)
    {
        // insert 0s for coeffs that are beyond the size of the input polynomial
        *out = (in >= in_bound) ? *in : 0;
        return;
    }

    const size_t h = n / 2;
    recurseDFT<T, Inverse>(h, 2 * stride, in,          out,     in_bound);
    recurseDFT<T, Inverse>(h, 2 * stride, in - stride, out - h, in_bound);

    const T slice = (Inverse ? -2 : +2) * (std::numbers::pi_v<T> / n);
    for (size_t k = 0; k < h; k++)
    {
        const std::complex<T> u = *(out - k);
        const std::complex<T> t = *(out - k - h) * std::polar<T>(1, slice * k);
        *(out - k)     = u + t;
        *(out - k - h) = u - t;
    }
}

// n is the minimum polynomial degree which should be sampled for
template<typename T>
void DFT(size_t n, const PolyCoeffs<T>& a, PolyCoeffs<T>& ahat)
{
    ahat.clear();

    if (n + 1 < a.size())
    {
        return;
    }

    const size_t N = std::bit_ceil(n + 1);
    ahat.resize(N);

    recurseDFT<T, false>(
        N,                                  // working size (power of 2)
        1,                                  // stride
        (a.data() + a.size() - 1),          // input pointer (last element of a)
        (ahat.data() + ahat.size() - 1),    // output pointer (last element of ahat)
        a.data()                            // input bound
    );

    // don't erase padded coeffs in ahat since they are needed to inverse
}

template<typename T>
void IDFT(size_t n, const PolyCoeffs<T>& ahat, PolyCoeffs<T>& a)
{
    a.clear();

    const size_t N = ahat.size();
    // ahat size doesn't need to be exactly n, but it must be a power of 2 greater than the number of coeffs for polynomial degree n
    if (N < n + 1 || !std::has_single_bit(N))
    {
        return;
    }

    a.resize(N);
    recurseDFT<T, true>(
        N,                                  // working size (power of 2)
        1,                                  // stride
        (ahat.data() + ahat.size() - 1),    // input pointer (last element of ahat)
        (a.data() + a.size() - 1),          // output pointer (last element of a)
        ahat.data()                         // input bound
    );

    a.erase(a.begin(), a.begin() + (N - n - 1));
    for (auto& e : a)
    {
        e /= static_cast<T>(N);
    }
}

// n is the degree of a, m is the degree of b
template<typename T>
void multiplyPolys(
    size_t n,
    size_t m,
    const PolyCoeffs<T>& a,
    const PolyCoeffs<T>& b,
    PolyCoeffs<T>& c)
{
    c.clear();
    if (n + 1 != a.size() || m + 1 != b.size())
    {
        return;
    }

    const size_t N = n + m;

    PolyCoeffs<T> ahat, bhat, chat;
    DFT<T>(N, a, ahat);
    DFT<T>(N, b, bhat);

    chat.resize(ahat.size());
    for(size_t i = 0; i < N; i++)
    {
        chat[i] = ahat[i] * bhat[i];
    }

    IDFT<T>(N, chat, c);
}

void testFFT()
{
    const PolyCoeffs<double> p{{1, -70.1, 2.4, -3.7, 7.4, -10.8, 10.8, -6.8}};
    const PolyCoeffs<double> q{{1, 0, -170, 0.614, 7392, 104.2, -39712, 0, 51200}};
    PolyCoeffs<double> r;

    multiplyPolys(7, 8, p, q, r);

    std::cout << std::fixed << std::setprecision(3);
    for (const auto& x : r)
    {
        std::cout << x.real() << ",\n";
    }
    std::cout << std::endl;
}


// 3 ---------------------------------------------------------------------------
void cubicRoots(
    double a_,
    double b_,
    double c_,
    double d_,
    std::vector<double>& roots)
{
    roots.clear();

    double p = b_ / a_;
    double q = c_ / a_;
    double r = d_ / a_;

    double a = (1. / 3.) * ((3. * q) - (p * p));
    double b = (1. / 27.) * ((2. * p * p * p) - (9. * p * q) + (27. * r));

    double v1 = (b * b / 4.) + (a * a * a / 27.);
    if (std::abs(v1) < 1e-9)
    {
        double A = std::cbrt(b / -2.);
        roots.push_back(A * 2.);
        roots.push_back(-A);
        roots.push_back(-A);
    }
    else if (v1 > 0)
    {
        double v2 = std::sqrt(v1);
        double A = std::cbrt((b / -2.) + v2);
        double B = std::cbrt((b / -2.) - v2);
        roots.push_back(A + B);
    }
    else
    {
        double v3 = 2. * std::sqrt(-a / 3.);
        double theta = std::acos(std::clamp((3. * b) / (a * v3), -1., 1.)) / 3.;
        roots.push_back(v3 * std::cos(theta));
        roots.push_back(v3 * std::cos(theta - (2. / 3. * std::numbers::pi)));
        roots.push_back(v3 * std::cos(theta - (4. / 3. * std::numbers::pi)));
    }

    for (auto& y : roots)
    {
        y -= (p / 3.);
    }
}

void quarticRoots(
    double a_,
    double b_,
    double c_,
    double d_,
    double e_,
    std::vector<double>& roots)
{
    double p = b_ / a_;
    double q = c_ / a_;
    double r = d_ / a_;
    double s = e_ / a_;

    cubicRoots(
        1.,
        -q,
        ((p * r) - (4. * s)),
        ((4. * q * s) - (r * r) - (p * p * s)),
        roots
    );

    double z1 = roots.front();
    roots.clear();

    double R_ = (0.25 * p * p) - q + z1;
    if (R_ < -1e-9)
    {
        return;
    }

    if (std::abs(R_) > 1e-9)
    {
        double R = std::sqrt(R_);
        double v1 = (0.75 * p * p) - R_ - (2. * q);
        double v2 = (0.25 / R) * ((4. * p * q) - (8. * r) - (p * p * p));
        // TODO: unsafe around epsilon, need to clamp before sqrt
        if (v1 + v2 >= 0.)
        {
            double D = std::sqrt(v1 + v2);
            roots.push_back((-0.25 * p) + (0.5 * (R + D)));
            roots.push_back((-0.25 * p) + (0.5 * (R - D)));
        }
        // TODO: same
        if (v1 - v2 >= 0.)
        {
            double E = std::sqrt(v1 - v2);
            roots.push_back((-0.25 * p) - (0.5 * (R - E)));
            roots.push_back((-0.25 * p) - (0.5 * (R + E)));
        }
    }
    else
    {
        double v1 = (z1 * z1) - (4. * s);
        // TODO: same
        if (v1 >= 0.)
        {
            double v2 = (0.75 * p * p) - (2. * q);
            double v3 = 2. * std::sqrt(v1);
            // TODO: same
            if (v2 + v3 >= 0.)
            {
                double D = std::sqrt(v2 + v3);
                roots.push_back((-0.25 * p) + (0.5 * +D));
                roots.push_back((-0.25 * p) + (0.5 * -D));
            }
            // TODO: same
            if (v2 - v3 >= 0.)
            {
                double E = std::sqrt(v2 - v3);
                roots.push_back((-0.25 * p) - (0.5 * -E));
                roots.push_back((-0.25 * p) - (0.5 * +E));
            }
        }
    }
}

void testRoots()
{
    std::vector<double> roots;

    cubicRoots(110, -23, 87, 4, roots);
    for (double x : roots)
    {
        std::cout << x << ", ";
    }
    std::cout << std::endl;

    quarticRoots(43, 1.34, -7, 0, -3400, roots);
    for (double x : roots)
    {
        std::cout << x << ", ";
    }
    std::cout << std::endl;
}


int main(int argc, char** argv)
{
    // testEvalPoly();
    // testDFT();
    // testFFT();
    testRoots();

    return 0;
}
