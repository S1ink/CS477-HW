#include <bit>
#include <array>
#include <cmath>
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

// void testDFT()
// {
//     // compare DFT against a naive O(N^2) DFT and check that IDFT round-trips
//     // (coefficients are stored highest degree first, so x_j = a[a.size() - 1 - j])
//     double max_dft_err = 0;
//     double max_idft_err = 0;
//     bool sizes_ok = true;
//     for (size_t deg = 0; deg < 20; deg++)
//     {
//         PolyCoeffs<double> a, ahat, back;
//         for (size_t i = 0; i <= deg; i++)
//         {
//             a.push_back({static_cast<double>(i + 1), static_cast<double>(i % 3)});
//         }

//         DFT<double>(deg, a, ahat);
//         const size_t N = ahat.size();
//         sizes_ok &= (N == std::bit_ceil(a.size()));
//         for (size_t k = 0; k < N; k++)
//         {
//             std::complex<double> s = 0;
//             for (size_t j = 0; j < a.size(); j++)
//             {
//                 s += a[a.size() - 1 - j] *
//                     std::polar(1., 2 * std::numbers::pi * j * k / N);
//             }
//             max_dft_err = std::max(max_dft_err, std::abs(s - ahat[N - 1 - k]));
//         }

//         IDFT<double>(deg, ahat, back);
//         if (back.size() != a.size())
//         {
//             sizes_ok = false;
//             continue;
//         }
//         for (size_t i = 0; i < a.size(); i++)
//         {
//             max_idft_err = std::max(max_idft_err, std::abs(back[i] - a[i]));
//         }
//     }
//     std::cout << "DFT vs naive max err (deg 0..19): " << max_dft_err << std::endl;
//     std::cout << "IDFT round-trip max err (deg 0..19): " << max_idft_err << std::endl;
//     std::cout << "output sizes " << (sizes_ok ? "ok" : "WRONG") << std::endl;

//     // invalid inputs should leave the output empty
//     PolyCoeffs<double> a{{1, 2, 3}}, ahat{{1, 1}}, back{{1, 1}};
//     DFT<double>(5, a, ahat);
//     std::cout << "DFT with wrong n -> size " << ahat.size() << " (expect 0)" << std::endl;
//     const PolyCoeffs<double> h3(3);
//     IDFT<double>(1, h3, back);
//     std::cout << "IDFT with non-power-of-2 input -> size " << back.size() << " (expect 0)" << std::endl;
// }

template<typename T>
void multiplyPolys(
    size_t n,
    size_t m,
    const PolyCoeffs<T>& a,
    const PolyCoeffs<T>& b,
    PolyCoeffs<T>& c)
{
    const size_t N = n + m;
    PolyCoeffs ahat, bhat, chat;
    DFT<T>(N, a, ahat);
    DFT<T>(N, b, bhat);

    chat.resize(N);
    for(size_t i = 0; i < N; i++)
    {
        chat[i] = ahat[i] * bhat[i];
    }

    IDFT<T>(N, chat, c);
}


int main(int argc, char** argv)
{
    testEvalPoly();
    // testDFT();

    return 0;
}
