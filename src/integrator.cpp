#include "../include/integrator.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include "../include/basis_functions.h"
#include "../include/fem.h"

std::vector<std::vector<double>>
Integrator::integrateForLocalMassMatrixForPyramide(
    const std::vector<Point>& nodes, const std::vector<int>& node_indexes) {
    const std::size_t n = node_indexes.size();
    std::vector<std::vector<double>> mass_matrix_local_temp(
        n, std::vector<double>(n, 0.0));

    std::vector<double> t;
    std::vector<double> w;

    t = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563,
         0.8611363115940526};
    w = {0.3478548451374539, 0.6521451548625461, 0.6521451548625461,
         0.3478548451374539};

    std::vector<double> pts(4);
    std::vector<double> wts(4);

#pragma unroll 4
    for (int i = 0; i < 4; ++i) {
        pts[i] = 0.5 * (t[i] + 1.0);
        wts[i] = 0.5 * w[i];
    }

    std::vector<std::vector<double>> jacobi(3, std::vector<double>(3));

    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
            for (int c = 0; c < 4; ++c) {
                double xi = pts[a];
                double eta = pts[b];
                double theta = pts[c];

                std::vector<double> psi(n);

                psi[0] = (1.0 - xi) * (1.0 - eta) * (1.0 - theta);
                psi[1] = xi * (1.0 - eta) * (1.0 - theta);
                psi[2] = (1.0 - xi) * eta * (1.0 - theta);
                psi[3] = xi * eta * (1.0 - theta);
                psi[4] = theta;

                Point phys{.x = 0.0, .y = 0.0, .z = 0.0};

#pragma unroll 4
                for (int ii = 0; ii < n; ++ii) {
                    const Point& p = nodes[node_indexes[ii]];
                    phys.x += psi[ii] * p.x;
                    phys.y += psi[ii] * p.y;
                    phys.z += psi[ii] * p.z;
                }

                BasisFunctions::calculateJacobiMatrix(nodes, node_indexes, phys,
                                                      jacobi);

                double jacobian = BasisFunctions::calculateDeterminant(jacobi);
                double abs_jacobian = std::abs(jacobian);

                double weight = wts[a] * wts[b] * wts[c];

                for (int i = 0; i < n; ++i) {
#pragma unroll 4
                    for (int j = 0; j < n; ++j) {
                        mass_matrix_local_temp[i][j] +=
                            weight * psi[i] * psi[j] * abs_jacobian;
                    }
                }
            }
        }
    }

    return mass_matrix_local_temp;
}

std::vector<std::vector<double>>
Integrator::integrateForLocalStiffnessMatrixForPyramide(
    const std::vector<Point>& nodes, const std::vector<int>& node_indexes) {
    const std::size_t n = node_indexes.size();

    std::vector<std::vector<double>> stiffness_matrix_local_temp(
        n, std::vector<double>(n, 0.0));

    std::vector<double> t;
    std::vector<double> w;

    t = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563,
         0.8611363115940526};
    w = {0.3478548451374539, 0.6521451548625461, 0.6521451548625461,
         0.3478548451374539};

    std::vector<double> pts(4);
    std::vector<double> wts(4);

#pragma unroll 4
    for (int i = 0; i < 4; ++i) {
        pts[i] = 0.5 * (t[i] + 1.0);
        wts[i] = 0.5 * w[i];
    }

    std::vector<std::vector<double>> jacobi_matrix(3, std::vector<double>(3));
    std::vector<std::vector<double>> inverted_jacobi_matrix(
        3, std::vector<double>(3));

    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
            for (int c = 0; c < 4; ++c) {
                double xi = pts[a];
                double eta = pts[b];
                double theta = pts[c];

                std::vector<double> psi(n);
                psi[0] = (1.0 - xi) * (1.0 - eta) * (1.0 - theta);
                psi[1] = xi * (1.0 - eta) * (1.0 - theta);
                psi[2] = (1.0 - xi) * eta * (1.0 - theta);
                psi[3] = xi * eta * (1.0 - theta);
                psi[4] = theta;

                Point phys{.x = 0.0, .y = 0.0, .z = 0.0};
#pragma unroll 4
                for (int ii = 0; ii < n; ++ii) {
                    const Point& p = nodes[node_indexes[ii]];
                    phys.x += psi[ii] * p.x;
                    phys.y += psi[ii] * p.y;
                    phys.z += psi[ii] * p.z;
                }

                BasisFunctions::calculateJacobiMatrix(nodes, node_indexes, phys,
                                                      jacobi_matrix);

                double jacobian =
                    BasisFunctions::calculateDeterminant(jacobi_matrix);
                double abs_jacobian = std::abs(jacobian);

                BasisFunctions::calculateInvertedMatrix(jacobi_matrix,
                                                        inverted_jacobi_matrix);

                std::vector<std::array<double, 3>> grads(n);
                for (int i = 0; i < n; ++i) {
                    std::vector<double> dpsi = BasisFunctions::
                        getDerivativeLinearBasisFunctionForPyramide(
                            i, nodes, phys, node_indexes);

#pragma unroll 4
                    for (int k = 0; k < 3; ++k) {
                        grads[i].at(k) =
                            (inverted_jacobi_matrix[0][k] * dpsi[0]) +
                            (inverted_jacobi_matrix[1][k] * dpsi[1]) +
                            (inverted_jacobi_matrix[2][k] * dpsi[2]);
                    }
                }

                double weight = wts[a] * wts[b] * wts[c];

                for (int i = 0; i < n; ++i) {
#pragma unroll 4
                    for (int j = 0; j < n; ++j) {
                        double dotprod = (grads[i][0] * grads[j][0]) +
                                         (grads[i][1] * grads[j][1]) +
                                         (grads[i][2] * grads[j][2]);
                        stiffness_matrix_local_temp[i][j] +=
                            weight * dotprod * abs_jacobian;
                    }
                }
            }
        }
    }

    return stiffness_matrix_local_temp;
}
