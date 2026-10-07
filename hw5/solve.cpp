#include <eigen3/Eigen/Core>

#include <iostream>


template<typename T, int N>
using Mat = Eigen::Matrix<T, N, N>;

template<typename T, int N>
void LUdcmp(const Mat<T, N>& A, Mat<T, N>& L, Mat<T, N>& U)
{
    Mat<T, N> P = Mat<T, N>::Identity();
    L.setIdentity();
    U.setZero();

    for(size_t j = 0; j < N; j++)
    {
        T max_val = 0;
        size_t max_row = 0;
        for(size_t i = j; i < N; i++)
        {
            const T v = std::abs(A.coeff(i, j));
            if(v > max_val)
            {
                max_val = v;
                max_row = i;
            }
        }
        //swap

        for(size_t i = 0; i <= j; i++)
        {
            T off = 0;
            for(size_t k = 0; k < i; k++)
            {
                off += L.coeff(i, k) * U.coeff(k, j);
            }
            U.coeffRef(i, j) = A.coeff(i, j) - off;
        }
        for(size_t i = j + 1; i < N; i++)
        {
            T off = 0;
            for(size_t k = 0; k < j; k++)
            {
                off += L.coeff(i, k) * U.coeff(k, j);
            }
            L.coeffRef(i, j) = (A.coeff(i, j) - off) / U.coeff(j, j);
        }
    }
}


int main(int argc, char** argv)
{

}
