#include <iostream>
#include <array>


using ScalarT = double;
using Vec4 = std::array<ScalarT, 4>;
using Mat4 = std::array<ScalarT, 16>;


// M = vn^T - (n*v)I4
void buildM(const Vec4& v, const Vec4& n, Mat4& M)
{
    const ScalarT dot = (
        v[0] * n[0] +
        v[1] * n[1] +
        v[2] * n[2] +
        v[3] * n[3]
    );

    M[0]  = v[0] * n[0] - dot;
    M[1]  = v[0] * n[1];
    M[2]  = v[0] * n[2];
    M[3]  = v[0] * n[3];

    M[4]  = v[1] * n[0];
    M[5]  = v[1] * n[1] - dot;
    M[6]  = v[1] * n[2];
    M[7]  = v[1] * n[3];

    M[8]  = v[2] * n[0];
    M[9]  = v[2] * n[1];
    M[10] = v[2] * n[2] - dot;
    M[11] = v[2] * n[3];

    M[12] = v[3] * n[0];
    M[13] = v[3] * n[1];
    M[14] = v[3] * n[2];
    M[15] = v[3] * n[3] - dot;
}

void printV4(const Vec4& v)
{
    std::cout << '(' << v[0] << ", " << v[1] << ", " << v[2] << ", " << v[3] << ')' << std::endl;
}

void printM4(const Mat4& m)
{
    std::cout << "[\n"
        << m[0]  << ", " << m[1]  << ", " << m[2]  << ", " << m[3]  << "\n"
        << m[4]  << ", " << m[5]  << ", " << m[6]  << ", " << m[7]  << "\n"
        << m[8]  << ", " << m[9]  << ", " << m[10] << ", " << m[11] << "\n"
        << m[12] << ", " << m[13] << ", " << m[14] << ", " << m[15] << "\n"
        << "]"
        << std::endl;
}

void mult4(const Mat4& m, const Vec4& v, Vec4& out)
{
    out[0] = (
        v[0] * m[0] +
        v[1] * m[1] +
        v[2] * m[2] +
        v[3] * m[3]);
    out[1] = (
        v[0] * m[4] +
        v[1] * m[5] +
        v[2] * m[6] +
        v[3] * m[7]);
    out[2] = (
        v[0] * m[8] +
        v[1] * m[9] +
        v[2] * m[10] +
        v[3] * m[11]);
    out[3] = (
        v[0] * m[12] +
        v[1] * m[13] +
        v[2] * m[14] +
        v[3] * m[15]);
}


void printSolution(const Vec4& v, const Vec4& n)
{
    static Mat4 m;
    static Vec4 x;

    buildM(v, n, m);

    std::cout << "================================" << std::endl;

    printM4(m);

    std::cout << "----------" << std::endl;
    mult4(m, {0, 0, 0, 1}, x);
    printV4(x);
    std::cout << "----------" << std::endl;
    mult4(m, {1, 0, 0, 1}, x);
    printV4(x);
    std::cout << "----------" << std::endl;
    mult4(m, {0, 1, 0, 1}, x);
    printV4(x);
    std::cout << "----------" << std::endl;
    mult4(m, {1, 1, 1, 1}, x);
    printV4(x);

    std::cout << "================================" << std::endl;
}


int main(int argc, char** argv)
{
    printSolution({2, -1,  1, 1}, {-1,  3,  2, -4});
    printSolution({1,  4, -1, 1}, { 5,  0, -3,  2});
    printSolution({1, -2,  3, 0}, { 0,  2,  3,  4});
    printSolution({0,  4,  9, 0}, { 7, -8,  0,  5});
}
