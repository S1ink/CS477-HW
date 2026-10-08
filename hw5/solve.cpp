// Compile with: g++ -std=c++20 -O2 -Isystem solve.cpp -o solve
// Eigen is a header-only linear algebra library: https://gitlab.com/libeigen/eigen
#include <eigen3/Eigen/Core>

#include <cmath>
#include <numbers>
#include <iomanip>
#include <iostream>


#define PI std::numbers::pi

template<typename T>
using MatX = Eigen::MatrixX<T>;


template<typename T>
bool LUdcmp(const MatX<T>& A, MatX<T>& P, MatX<T>& L, MatX<T>& U)
{
    if(A.rows() != A.cols())
    {
        return false;
    }

    const size_t N = static_cast<size_t>(A.rows());
    MatX<T> A_ = A;

    P.resize(N, N);
    P.setIdentity();

    L.resize(N, N);
    L.setIdentity();

    U.resize(N, N);
    U.setZero();

    // compute the dot product between part of a column in U and part of a row in L -
    // starting from top/left and iterating SIZE elements
    #define SUBPRODUCT(L_ROW, U_COL, SIZE) \
        (SIZE > 0 ? (L.block(L_ROW, 0, 1, SIZE) \
            * U.block(0, U_COL, SIZE, 1)).coeff(0, 0) : 0)

    // iterate through columns
    for(size_t j = 0; j < N; j++)
    {
        // compute U in this column
        for(size_t i = 0; i < j; i++)
        {
            U.coeffRef(i, j) = A_.coeff(i, j) - SUBPRODUCT(i, j, i);
        }

        // compute pivot
        T max_val = 0;
        size_t max_row = j;
        for(size_t i = j; i < N; i++)
        {
            const T v = std::abs(A_.coeff(i, j) - SUBPRODUCT(i, j, j));
            if(v > max_val)
            {
                max_val = v;
                max_row = i;
            }
        }
        // exit if singular
        if(max_val < 1e-7)
        {
            return false;
        }
        // perform swap
        if (max_row != j)
        {
            A_.row(max_row).swap(A_.row(j));
            P.row(max_row).swap(P.row(j));
            // swap the parts of L that we have already computed
            if (j > 0)
            {
                L.block(max_row, 0, 1, j).swap(L.block(j, 0, 1, j));
            }
        }

        // compute part of U on the diagonal since it depended on the swap
        U.coeffRef(j, j) = A_.coeff(j, j) - SUBPRODUCT(j, j, j);

        // compute L in this column
        for(size_t i = j + 1; i < N; i++)
        {
            L.coeffRef(i, j) =
                (A_.coeff(i, j) - SUBPRODUCT(i, j, j)) / U.coeff(j, j);
        }
    }

    #undef SUBPRODUCT

    return true;
}

template<typename T>
bool LUbksub(const MatX<T>& A, MatX<T>& x, const MatX<T>& b)
{
    if(b.rows() != A.rows())
    {
        return false;
    }

    const size_t N = static_cast<size_t>(A.rows());
    MatX<T> P, L, U;
    if(LUdcmp(A, P, L, U))
    {
        const size_t cols = static_cast<size_t>(b.cols());

        MatX<T> Pb = P * b;
        MatX<T> y = MatX<T>(N, 1);
        x.resize(N, cols);

        for(size_t j = 0; j < cols; j++)
        {
            for(size_t i = 0; i < N; i++)
            {
                const T off = i > 0
                    ? (L.block(i, 0, 1, i) * y.block(0, 0, i, 1)).coeff(0, 0)
                    : 0;
                y.coeffRef(i, 0) = Pb.coeff(i, j) - off;
            }
            for(size_t i = N - 1; i + 1 > 0; i--)
            {
                const T off = N - i > 1
                    ? (U.block(i, i + 1, 1, N - i - 1)
                        * x.block(i + 1, j, N - i - 1, 1)).coeff(0, 0)
                    : 0;
                x.coeffRef(i, j) = (y.coeff(i, 0) - off) / U.coeff(i, i);
            }
        }

        return true;
    }

    return false;
}


void runSim()
{
    constexpr double L1 = 4;
    constexpr double L2 = 3;
    constexpr double L3 = 2;
    constexpr double dt = 0.1;

    const MatX<double> v{{0.2}, {-0.3}, {-0.2}};
    MatX<double>
        theta{{PI / 18}, {PI / 9}, {PI / 6}},
        thetadot,
        J = MatX<double>(3, 3);
    J.row(2).setOnes();

    // print one row of the table: t, theta_1, theta_2, theta_3
    const auto printRow = [&theta](double t)
    {
        std::cout << std::setprecision(1) << std::setw(8) << t
            << std::setprecision(5);
        for(size_t k = 0; k < 3; k++)
        {
            std::cout << std::setw(12) << theta(k);
        }
        std::cout << '\n';
    };

    std::cout << std::fixed << std::setprecision(5) << std::left
        << std::setw(8) << "t"
        << std::setw(12) << "theta_1"
        << std::setw(12) << "theta_2"
        << std::setw(12) << "theta_3" << '\n';
    printRow(0);
    for(size_t i = 0; i < 20; i++)
    {
        // 1. update jacobian based on current state
        J.coeffRef(0, 2) = (-L3 * std::sin(theta.sum()));
        J.coeffRef(0, 1) = (-L2 * std::sin(theta(0) + theta(1)) + J.coeff(0, 2));
        J.coeffRef(0, 0) = (-L1 * std::sin(theta(0)) + J.coeff(0, 1));
        J.coeffRef(1, 2) = (+L3 * std::cos(theta.sum()));
        J.coeffRef(1, 1) = (+L2 * std::cos(theta(0) + theta(1)) + J.coeff(1, 2));
        J.coeffRef(1, 0) = (+L1 * std::cos(theta(0)) + J.coeff(1, 1));

        // 2. solve system
        if(!LUbksub(J, thetadot, v))
        {
            std::cerr << "error: singular Jacobian at t = "
                << (dt * i) << std::endl;
            return;
        }

        // 3. integrate
        theta += thetadot * dt;
        printRow(dt * (i + 1));
    }
}


int main(int argc, char** argv)
{
    using MatXD = MatX<double>;

    MatXD A{
        { 11,  2,  -5,   6,  48 },
        {  1,  0,  17,  29, -21 },
        { -2,  4,  55, -61,   0 },
        { 41, 97, -32,  47,  23 },
        { -6,  9,  -4,  -8,  50 },
    };

    MatXD P, L, U;

    if(LUdcmp(A, P, L, U))
    {
        std::cout << "A:\n" << A << std::endl;
        std::cout << "P:\n" << P << std::endl;
        std::cout << "L:\n" << L << std::endl;
        std::cout << "U:\n" << U << std::endl;

        std::cout << "PA:\n" << (P * A) << std::endl;
        std::cout << "LU:\n" << (L * U) << std::endl;

        std::cout << "Diff:\n" << ((P * A) - (L * U)) << std::endl;
    }

    MatXD x, b{{4}, {0}, {-7}, {-2}, {-11}};

    if(LUbksub(A, x, b))
    {
        std::cout << "x:\n" << x << std::endl;
        std::cout << "Ax:\n" << (A * x) << std::endl;
    }

    std::cout << "==================================================" << std::endl;

    runSim();
}
