#include <array>
#include <vector>
#include <numbers>
#include <complex>
#include <cstdint>
#include <iostream>
#include <type_traits>


template<typename T>
using PolyCoeffs = std::vector<std::complex<T>>;
template<typename T>
using PolyEvaluation = std::array<std::complex<T>, 2>;


// 1 ---------------------------------------------------------------------------
template<typename T>
void evalPoly(
    size_t n,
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

    const PolyCoeffs<double> test{{1, 2, 1}};
    const PolyCoeffs<double> a{
        {1, 0, -170, 0, 7392, 0, -39712, 0, 51200}
    };
    PolyEvaluation<double> v;

    evalPoly<double>(test, 7, v);
    std::cout << v[0] << ", " << v[1] << std::endl;

    evalPoly<double>(a, 1.414214, v);
    std::cout << v[0] << ", " << v[1] << std::endl;

    evalPoly<double>(a, 1. + 2i, v);
    std::cout << v[0] << ", " << v[1] << std::endl;
}


// 2 ---------------------------------------------------------------------------
template<typename T>
inline T strideAccess(const std::vector<T>& v, size_t stride, size_t i)
{
    size_t 
    if (i < v.size())
    {
        size_t v_i = v.size() - 1 - i;

    }
}


template<typename T, bool Inverse>
void recurseDFT(
    size_t n,
    size_t stride,
    const T* in,
    T* out)
{
    // if (n == 1)
    // {
    //     out[0] = a[0];
    //     return;
    // }

    // const size_t h = n / 2;
    // fftRec(h, a,          2 * stride, out,     sign);  // evens -> out[0 .. h)
    // fftRec(h, a + stride, 2 * stride, out + h, sign);  // odds  -> out[h .. n)

    // const std::complex<T> omega_n =
    //     std::polar(T(1), sign * 2 * std::numbers::pi_v<T> / T(n));
    // std::complex<T> omega = 1;
    // for (size_t k = 0; k < h; k++)
    // {
    //     const std::complex<T> u = out[k];
    //     const std::complex<T> t = omega * out[k + h];
    //     out[k]     = u + t;
    //     out[k + h] = u - t;
    //     omega *= omega_n;
    // }
}

template<typename T>
void DFT(size_t n, const PolyCoeffs<T>& a, PolyCoeffs<T>& ahat)
{
    if (n != a.size())
    {
        return;
    }

    if (ahat.size() != a.size())
    {
        ahat.resize(a.size());
    }

    if (n == 1)
    {
        ahat[0] = a[0];
        return;
    }

    const size_t n_2 = (n + 1) / 2;

    std::complex<T>
        omega_n = std::polar<T>(1, 2 * std::numbers::pi / n),
        omega = 1;

    PolyCoeffs<T> a0, a1, a0h, a1h;
    a0.resize(n_2);
    a1.resize(n_2);
    for (size_t i = 0; i < n; i += 2)
    {
        a0[i / 2] = a[i];
        a1[i / 2] = (i + 1 < n) ? a[i + 1] : 0;
    }

    DFT<T>(n_2, a0, a0h);
    DFT<T>(n_2, a1, a1h);

    for (size_t i = 0; i < n_2; i++)
    {
        ahat[i] = a0h[i] + omega * a1h[i];
        if (i + n_2 < n)
        {
            ahat[i + n_2] = a0h[i] - omega * a1h[i];
        }
        omega = omega * omega_n;
    }
}

template<typename T>
void IDFT(size_t n, const PolyCoeffs<T>& ahat, PolyCoeffs<T>& a)
{
    if (n != ahat.size())
    {
        return;
    }

    if (a.size() != ahat.size())
    {
        a.resize(ahat.size());
    }

    if (n == 1)
    {
        a[0] = ahat[0];
        return;
    }

    const size_t n_2 = (n + 1) / 2;

    std::complex<T>
        omega_n = std::polar<T>(1, -2 * std::numbers::pi / n),
        omega = 1;

    PolyCoeffs<T> a0, a1, a0h, a1h;
    a0h.resize(n_2);
    a1h.resize(n_2);
    for (size_t i = 0; i < n; i += 2)
    {
        a0h[i / 2] = ahat[i];
        a1h[i / 2] = (i + 1 < n) ? ahat[i + 1] : 0;
    }

    IDFT<T>(n_2, a0h, a0);
    IDFT<T>(n_2, a1h, a1);

    for (size_t i = 0; i < n_2; i++)
    {
        a[i] = (a0[i] + omega * a1[i]) / n;
        if (i + n_2 < n)
        {
            a[i + n_2] = (a0[i] - omega * a1[i]) / n;
        }
        omega = omega * omega_n;
    }
}

template<typename T>
void multiplyPolys(
    size_t n,
    size_t m,
    const PolyCoeffs<T>& a,
    const PolyCoeffs<T>& b,
    PolyCoeffs<T>& c)
{

}


int main(int argc, char** argv)
{
    testEvalPoly();

    return 0;
}
