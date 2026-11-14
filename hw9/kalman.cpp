#include <eigen3/Eigen/Core>
#include <eigen3/Eigen/Dense>

#include <cmath>
#include <random>
#include <iostream>


using Mat2 = Eigen::Matrix2d;
using Vec2 = Eigen::Vector2d;
using RowVec2 = Eigen::RowVector2d;

int main(int argc, char** argv)
{
    std::random_device rd{};
    const auto w_seed = rd();
    const auto nu_seed = rd();

    std::mt19937 w_gen{w_seed};
    std::mt19937 nu_gen{nu_seed};
    std::normal_distribution<double> var10_dist{0., std::sqrt(10.)};

    Mat2 F{
        {0.5, 2},
        {0, 1}
    };
    RowVec2 H{1, 0};

    Mat2 Q{
        {0, 0},
        {0, 10}
    };
    double R = 10.;

    Vec2 x_sim{650, 250}, x_est{600, 200};
    Mat2 P{
        {500, 0},
        {0, 200}
    };

    Vec2 K;

    std::cout
        << "w seed is " << w_seed
        << ", nu seed is " << nu_seed << std::endl;
    std::cout
        << "k, p, p_hat, f, f_hat, sigma_p, sigma_f\n"
        << "0, " << x_sim[0] << ", " << x_est[0] << ", " << x_sim[1]
        << ", " << x_est[1] << ", " << std::sqrt(P(0, 0))
        << ", " << std::sqrt(P(1, 1)) << std::endl;
    for(size_t k = 1; k <= 40; k++)
    {
        // 1. simulate
        x_sim = F * x_sim;
        x_sim[1] += var10_dist(nu_gen);

        // 2. sample measurement
        double y = x_sim[0] + var10_dist(w_gen);

        // 3. kalman update
        x_est = F * x_est;
        P = (F * P * F.transpose()) + Q;
        K = P * H.transpose() / (H * P * H.transpose() + R);
        x_est += K * (y - H * x_est);
        P = (Mat2::Identity() - K * H) * P;

        // 4. log
        std::cout
            << k << ", " << x_sim[0] << ", " << x_est[0] << ", " << x_sim[1]
            << ", " << x_est[1] << ", " << std::sqrt(P(0, 0))
            << ", " << std::sqrt(P(1, 1)) << std::endl;
    }

    return 0;
}
