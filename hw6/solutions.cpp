// Compile: g++ -std=c++20 -O2 solutions.cpp -o solutions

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

template<typename T>
std::ostream& operator<<(std::ostream& os, const std::complex<T>& x)
{
    const bool valid_re =
        std::abs(x.real()) > 16 * std::numeric_limits<T>::epsilon();
    const bool valid_im =
        std::abs(x.imag()) > 16 * std::numeric_limits<T>::epsilon();

    if (valid_re)
    {
        os << x.real();
        if (valid_im)
        {
            os << (x.imag() < 0 ? " - " : " + ") << std::abs(x.imag()) << "i";
        }
    }
    else if (valid_im)
    {
        os << x.imag() << "i";
    }
    else
    {
        os << T(0);
    }
    return os;
}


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

    const PolyCoeffs<double> a{{1, 0, -170, 0, 7392, 0, -39712, 0, 51200}};
    PolyEvaluation<double> v;

    std::cout << "1b. ----------------------------------------";

    evalPoly<double>(a, 1.414214, v);
    std::cout
        << "\n\tp(1.414214)  = " << v[0]
        << "\n\tp'(1.414214) = " << v[1];

    evalPoly<double>(a, 1. + 2i, v);
    std::cout
        << "\n\tp(1 + 2i)    = " << v[0]
        << "\n\tp'(1 + 2i)   = " << v[1];

    std::cout << '\n' << std::endl;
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
    for(size_t i = 0; i < ahat.size(); i++)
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

    auto precision = std::cout.precision();
    auto flags = std::cout.flags();
    std::cout << "2d. ----------------------------------------";

    std::cout << "\n\tp(x) * q(x) =";
    std::cout << std::setprecision(10) << std::right;
    for (size_t i = 0; i < r.size(); i++)
    {
        std::cout << "\n\t" << std::setw(12) << r[i].real();
        if (i + 1 < r.size())
        {
            std::cout << " x^" << (r.size() - i - 1) << " +";
        }
    }
    std::cout << '\n' << std::endl;
    std::cout.precision(precision);
    std::cout.flags(flags);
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

    double z1 = *std::max_element(roots.begin(), roots.end());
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

    std::cout << "3b. ----------------------------------------";

    cubicRoots(110, -23, 87, 4, roots);
    std::cout << "\n\tReal roots of p(x):";
    for (double x : roots)
    {
        std::cout << "\n\t  " << x;
    }

    quarticRoots(43, 1.34, -7, 0, -3400, roots);
    std::cout << "\n\tReal roots of q(x):";
    for (double x : roots)
    {
        std::cout << "\n\t  " << x;
    }
    std::cout << '\n' << std::endl;
}


// 4 ---------------------------------------------------------------------------
template<typename T, size_t MaxIterations = 200>
std::complex<T> muller(
    const PolyCoeffs<T>& a_,
    std::complex<T> x0,
    std::complex<T> x1,
    std::complex<T> x2)
{
    constexpr T TOLERANCE = 64 * std::numeric_limits<T>::epsilon();

    PolyEvaluation<T> eval;
    std::complex<T> f0, f1, f2, d0, d1, a, b, s1, s2, dx;

    evalPoly<T>(a_, x0, eval); f0 = eval[0];
    evalPoly<T>(a_, x1, eval); f1 = eval[0];
    evalPoly<T>(a_, x2, eval); f2 = eval[0];

    for (size_t i = 0; (i < MaxIterations) && (f2 != T(0)); i++)
    {
        d0 = (f0 - f1) / (x0 - x1);
        d1 = (f1 - f2) / (x1 - x2);

        a = (d0 - d1) / (x0 - x2);
        b = d1 + a * (x2 - x1);

        s1 = std::sqrt((b * b) - (T(4) * a * f2));
        s2 = std::abs(b - s1) >= std::abs(b + s1) ? (b - s1) : (b + s1);

        x0 = x1;
        x1 = x2;
        f0 = f1;
        f1 = f2;

        dx = ((T(-2) * f2) / s2);
        x2 += dx;
        if (std::abs(dx) <= TOLERANCE * std::max<T>(std::abs(x2), 1))
        {
            break;
        }

        evalPoly<T>(a_, x2, eval);
        f2 = eval[0];
    }

    return x2;
}

template<typename T>
void deflateLinear(PolyCoeffs<T>& a, std::complex<T> r)
{
    for (size_t i = 1; i < a.size(); i++)
    {
        a[i] += r * a[i - 1];
    }
    // discard remainder
    a.pop_back();
}

// divide by x^2 + p x + q, with p = -2 Re(r), q = |r|^2  (keeps real coeffs real)
template<typename T>
void deflateConjugatePair(PolyCoeffs<T>& a, std::complex<T> r)
{
    const T p = -2 * r.real();
    const T q = std::norm(r);
    for (size_t i = 1; i < a.size(); i++)
    {
        a[i] -= p * a[i - 1] + (i >= 2 ? q * a[i - 2] : T(0));
    }
    // discard 2-term remainder
    a.pop_back();
    a.pop_back();
}

template<typename T, size_t MaxIterations = 20>
std::complex<T> polish(const PolyCoeffs<T>& orig, std::complex<T> x)
{
    constexpr T TOLERANCE = 4 * std::numeric_limits<T>::epsilon();
    PolyEvaluation<T> v;
    for (size_t i = 0; i < MaxIterations; i++)
    {
        evalPoly(orig, x, v);
        // multiple root / flat spot
        if (v[1] == T(0))
        {
            break;
        }
        const auto dx = v[0] / v[1];
        x -= dx;
        if (std::abs(dx) <= TOLERANCE * std::abs(x))
        {
            break;
        }
    }
    return x;
}

template<typename T>
void polyRoots(const PolyCoeffs<T>& orig_, std::vector<std::complex<T>>& roots)
{
    roots.clear();
    PolyCoeffs<T> a = orig_;
    while (a.size() > 1 && a.front() == T(0))
    {
        // remove leading zeros
        a.erase(a.begin());
    }
    const PolyCoeffs<T> orig = a;
    while (a.size() > 1 && a.back() == T(0))
    {
        roots.push_back(0); a.pop_back();
    }

    const bool realCoeffs = std::all_of(
        a.begin(),
        a.end(),
        [](const auto& z) { return z.imag() == T(0); }
    );

    while (a.size() > 1)
    {
        const size_t n = a.size() - 1;
        if (n == 1)
        {
            roots.push_back(-a[1] / a[0]);
            break;
        }
        if (n == 2)
        {
            // a x^2 + b x + c, complex coefficients
            const auto s = std::sqrt(a[1] * a[1] - T(4) * a[0] * a[2]);
            const auto qq = T(-0.5) *
                ((std::abs(a[1] + s) >= std::abs(a[1] - s)) ?
                    a[1] + s : a[1] - s);
            if (qq == T(0))
            {
                roots.push_back(0);
                roots.push_back(0);
            }
            else
            {
                roots.push_back(qq / a[0]);
                roots.push_back(a[2] / qq);
            }
            break;
        }

        if (realCoeffs && (n == 3 || n == 4))
        {
            std::vector<double> rr;
            if (n == 3)
            {
                cubicRoots(
                    a[0].real(),
                    a[1].real(),
                    a[2].real(),
                    a[3].real(),
                    rr
                );
            }
            else
            {
                quarticRoots(
                    a[0].real(),
                    a[1].real(),
                    a[2].real(),
                    a[3].real(),
                    a[4].real(),
                    rr
                );
            }
            if (!rr.empty())
            {
                for (double x : rr)
                {
                    const auto r = polish<T>(orig, std::complex<T>(x));
                    roots.push_back(r);
                    deflateLinear<T>(a, std::complex<T>(r.real()));
                }
                // leftover (if any) is degree 2
                continue;
            }
            // quartic with no real roots: fall through to Muller
        }

        auto r = polish<T>(orig, muller<T>(a, -1, 1, 0));
        if (realCoeffs && std::abs(r.imag()) <= 1e-10 * std::abs(r))
        {
            r = r.real();
            roots.push_back(r);
            deflateLinear<T>(a, r);
        }
        else if (realCoeffs)
        {
            roots.push_back(r);
            roots.push_back(std::conj(r));
            deflateConjugatePair<T>(a, r);
        }
        else
        {
            roots.push_back(r);
            deflateLinear<T>(a, r);
        }
    }
}

void testPolyRoots()
{
    const PolyCoeffs<double> p = {{1, -3.7, 7.4, -10.8, 10.8, -6.8}};
    const PolyCoeffs<double> q = {{1, -0.843121, -8.35979, 10.1887, 14.6196, -25.7634, 9.14636, -0.360996, -0.180591, 0.00787276}};
    PolyCoeffs<double> roots;

    std::cout << "4b. ----------------------------------------";

    polyRoots(p, roots);
    std::cout << "\n\tRoots of p(x):";
    for (auto x : roots)
    {
        std::cout << "\n\t  " << x;
    }

    polyRoots(q, roots);
    std::cout << "\n\tRoots of q(x):";
    for (auto x : roots)
    {
        std::cout << "\n\t  " << x;
    }
    std::cout << '\n' << std::endl;
}


int main(int argc, char** argv)
{
    testEvalPoly();
    testFFT();
    testRoots();
    testPolyRoots();

    return 0;
}
