// compile with: g++ -std=c++20 -O2 -Isystem fitline.cpp -o fitline

#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Dense>
#include <eigen3/Eigen/Eigenvalues>
#include <iostream>


/* Returned vector contains a, b, c, for the fitted line ax + by = c */
template<typename T>
Eigen::Vector<T, 3> fitLine(const Eigen::Matrix<T, 2, -1>& data)
{
    Eigen::Vector<T, 2> centroid = data.rowwise().mean();
    Eigen::Matrix<T, 2, -1> aligned = data.colwise() - centroid;
    Eigen::Matrix<T, 2, 2> cov = aligned * aligned.transpose();

    Eigen::SelfAdjointEigenSolver<Eigen::Matrix<T, 2, 2>> solver{cov};
    Eigen::Vector<T, 2> vec = solver.eigenvectors().col(0);
    return Eigen::Vector<T, 3>{ vec[0], vec[1], vec.dot(centroid) };
}


int main(int argc, char** argv)
{
    Eigen::Matrix2Xd data{
        {0, 1, 2, 3, 4, 5, 6, 7, 8, 9},
        {0.905877, 1.21214, 0.744417, -0.099021, -0.268071, -1.035455, -1.28139, -1.36631, -1.80558, -2.13389}
    };

    auto l = fitLine(data);
    std::cout << "a: " << l[0] << "\nb: " << l[1] << "\nc: " << l[2] << std::endl;

    return 0;
}
