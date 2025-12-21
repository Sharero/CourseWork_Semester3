#include "../include/basis_functions.h"

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <vector>

void BasisFunctions::multiplyMatrixByVector(
    const std::vector<std::vector<double>>& matrix,
    const std::vector<double>& x, std::vector<double>& result) {
    std::size_t n = matrix.size();

    for (int i = 0; i < n; ++i) {
#pragma unroll 4
        for (int j = 0; j < n; ++j) {
            result[i] += matrix[i][j] * x[j];
        }
    }
}

double BasisFunctions::calculateDeterminant(
    std::vector<std::vector<double>> matrix) {
    const std::size_t n = matrix.size();
    double det_sign = 1.0;
    const double eps = 1e-18;

    for (std::size_t col = 0; col < n; ++col) {
        std::size_t pivot = col;
        double max_val = std::abs(matrix[col][col]);

#pragma unroll 4
        for (std::size_t row = col + 1; row < n; ++row) {
            double val = std::abs(matrix[row][col]);
            if (val > max_val) {
                max_val = val;
                pivot = row;
            }
        }

        if (pivot != col) {
            std::swap(matrix[pivot], matrix[col]);
            det_sign = -det_sign;
        }

        double diag = matrix[col][col];
        for (std::size_t row = col + 1; row < n; ++row) {
            double factor = matrix[row][col] / diag;
#pragma unroll 4
            for (std::size_t c = col; c < n; ++c) {
                matrix[row][c] -= factor * matrix[col][c];
            }
        }
    }

    double det = det_sign;
#pragma unroll 4
    for (std::size_t i = 0; i < n; ++i) {
        det *= matrix[i][i];
    }

    return det;
}

void BasisFunctions::calculateJacobiMatrix(
    const std::vector<Point>& nodes, const std::vector<int>& node_indexes,
    const Point& point, std::vector<std::vector<double>>& jacobi) {
    double xi = 0.0;
    double eta = 0.0;
    double theta = 0.0;

    calculateLocalCoordinates(point, nodes[node_indexes[0]],
                              nodes[node_indexes[1]], nodes[node_indexes[2]],
                              nodes[node_indexes[3]], nodes[node_indexes[4]],
                              xi, eta, theta);

    for (int i = 0; i < 3; ++i) {
#pragma unroll 4
        for (int j = 0; j < 3; ++j) {
            jacobi[i][j] = 0.0;
        }
    }

#pragma unroll 4
    for (int a = 0; a < 5; ++a) {
        std::vector<double> dpsi = getDerivativeLinearBasisFunctionForPyramide(
            a, nodes, point, node_indexes);

        jacobi[0][0] += nodes[node_indexes[a]].x * dpsi[0];
        jacobi[0][1] += nodes[node_indexes[a]].x * dpsi[1];
        jacobi[0][2] += nodes[node_indexes[a]].x * dpsi[2];

        jacobi[1][0] += nodes[node_indexes[a]].y * dpsi[0];
        jacobi[1][1] += nodes[node_indexes[a]].y * dpsi[1];
        jacobi[1][2] += nodes[node_indexes[a]].y * dpsi[2];

        jacobi[2][0] += nodes[node_indexes[a]].z * dpsi[0];
        jacobi[2][1] += nodes[node_indexes[a]].z * dpsi[1];
        jacobi[2][2] += nodes[node_indexes[a]].z * dpsi[2];
    }
}

void BasisFunctions::calculateInvertedMatrix(
    const std::vector<std::vector<double>>& a,
    std::vector<std::vector<double>>& inverted_a) {
    const std::size_t n = a.size();

    std::vector<std::vector<double>> extended_a(
        n, std::vector<double>(2 * n, 0.0));

    for (std::size_t i = 0; i < n; i++) {
#pragma unroll 4
        for (std::size_t j = 0; j < n; j++) {
            extended_a[i][j] = a[i][j];
        }

        extended_a[i][n + i] = 1.0;
    }

    for (std::size_t col = 0; col < n; col++) {
        std::size_t pivot = col;
        double max_val = std::abs(extended_a[col][col]);

#pragma unroll 4
        for (std::size_t row = col + 1; row < n; row++) {
            double val = std::abs(extended_a[row][col]);
            if (val > max_val) {
                max_val = val;
                pivot = row;
            }
        }

        if (pivot != col) {
            std::swap(extended_a[pivot], extended_a[col]);
        }

        const double diag = extended_a[col][col];
#pragma unroll 4
        for (std::size_t j = 0; j < 2 * n; j++) {
            extended_a[col][j] /= diag;
        }

        for (std::size_t row = 0; row < n; row++) {
            if (row == col) {
                continue;
            }

            const double factor = extended_a[row][col];
#pragma unroll 4
            for (std::size_t j = 0; j < 2 * n; j++) {
                extended_a[row][j] -= factor * extended_a[col][j];
            }
        }
    }

    for (std::size_t i = 0; i < n; i++) {
#pragma unroll 4
        for (std::size_t j = 0; j < n; j++) {
            inverted_a[i][j] = extended_a[i][n + j];
        }
    }
}

void BasisFunctions::calculateLocalCoordinates(
    Point physical_point, Point node_0, Point node_1, Point node_2,
    Point node_3, Point vertex, double& ksi_parameter, double& eta_parameter,
    double& tetta_parameter) {
    Point const center_of_base = {
        .x = (node_0.x + node_1.x + node_2.x + node_3.x) / 4.0,
        .y = (node_0.y + node_1.y + node_2.y + node_3.y) / 4.0,
        .z = (node_0.z + node_1.z + node_2.z + node_3.z) / 4.0};

    Point const vertice_0_minus_1 = {.x = node_1.x - node_0.x,
                                     .y = node_1.y - node_0.y,
                                     .z = node_1.z - node_0.z};

    Point const vertice_0_minus_4 = {.x = node_2.x - node_0.x,
                                     .y = node_2.y - node_0.y,
                                     .z = node_2.z - node_0.z};

    Point const vertice_0_minus_point = {.x = physical_point.x - node_0.x,
                                         .y = physical_point.y - node_0.y,
                                         .z = physical_point.z - node_0.z};

    double const norm_of_vertice_0_minus_1 =
        (vertice_0_minus_1.x * vertice_0_minus_1.x) +
        (vertice_0_minus_1.y * vertice_0_minus_1.y) +
        (vertice_0_minus_1.z * vertice_0_minus_1.z);

    double const norm_of_vertice_0_minus_4 =
        (vertice_0_minus_4.x * vertice_0_minus_4.x) +
        (vertice_0_minus_4.y * vertice_0_minus_4.y) +
        (vertice_0_minus_4.z * vertice_0_minus_4.z);

    ksi_parameter = (vertice_0_minus_point.x * vertice_0_minus_1.x +
                     vertice_0_minus_point.y * vertice_0_minus_1.y +
                     vertice_0_minus_point.z * vertice_0_minus_1.z) /
                    norm_of_vertice_0_minus_1;

    eta_parameter = (vertice_0_minus_point.x * vertice_0_minus_4.x +
                     vertice_0_minus_point.y * vertice_0_minus_4.y +
                     vertice_0_minus_point.z * vertice_0_minus_4.z) /
                    norm_of_vertice_0_minus_4;

    Point const vetice_vertex_minus_center = {
        .x = (vertex.x - center_of_base.x),
        .y = (vertex.y - center_of_base.y),
        .z = (vertex.z - center_of_base.z)};

    double const norm_of_vetice_vertex_minus_center =
        (vetice_vertex_minus_center.x * vetice_vertex_minus_center.x) +
        (vetice_vertex_minus_center.y * vetice_vertex_minus_center.y) +
        (vetice_vertex_minus_center.z * vetice_vertex_minus_center.z);

    Point const vetice_point_minus_center = {
        .x = physical_point.x - center_of_base.x,
        .y = physical_point.y - center_of_base.y,
        .z = physical_point.z - center_of_base.z};

    tetta_parameter =
        (vetice_point_minus_center.x * vetice_vertex_minus_center.x +
         vetice_point_minus_center.y * vetice_vertex_minus_center.y +
         vetice_point_minus_center.z * vetice_vertex_minus_center.z) /
        norm_of_vetice_vertex_minus_center;
}

void BasisFunctions::calculateDerivativeLocalCoordinates(
    Point node_0, Point node_1, Point node_2, Point node_3, Point vertex,
    std::vector<double>& d_ksi_parameter, std::vector<double>& d_eta_parameter,
    std::vector<double>& d_tetta_parameter) {
    Point edge_xi = {.x = node_1.x - node_0.x,
                     .y = node_1.y - node_0.y,
                     .z = node_1.z - node_0.z};

    Point edge_eta = {.x = node_2.x - node_0.x,
                      .y = node_2.y - node_0.y,
                      .z = node_2.z - node_0.z};

    Point center = {.x = (node_0.x + node_1.x + node_2.x + node_3.x) / 4.0,
                    .y = (node_0.y + node_1.y + node_2.y + node_3.y) / 4.0,
                    .z = (node_0.z + node_1.z + node_2.z + node_3.z) / 4.0};

    Point edge_theta = {.x = vertex.x - center.x,
                        .y = vertex.y - center.y,
                        .z = vertex.z - center.z};

    double norm_xi = (edge_xi.x * edge_xi.x) + (edge_xi.y * edge_xi.y) +
                     (edge_xi.z * edge_xi.z);
    double norm_eta = (edge_eta.x * edge_eta.x) + (edge_eta.y * edge_eta.y) +
                      (edge_eta.z * edge_eta.z);
    double norm_theta = (edge_theta.x * edge_theta.x) +
                        (edge_theta.y * edge_theta.y) +
                        (edge_theta.z * edge_theta.z);

    d_ksi_parameter[0] = edge_xi.x / norm_xi;
    d_ksi_parameter[1] = edge_xi.y / norm_xi;
    d_ksi_parameter[2] = edge_xi.z / norm_xi;

    d_eta_parameter[0] = edge_eta.x / norm_eta;
    d_eta_parameter[1] = edge_eta.y / norm_eta;
    d_eta_parameter[2] = edge_eta.z / norm_eta;

    d_tetta_parameter[0] = edge_theta.x / norm_theta;
    d_tetta_parameter[1] = edge_theta.y / norm_theta;
    d_tetta_parameter[2] = edge_theta.z / norm_theta;
}

double BasisFunctions::getLinearBasisFunctionForCube(
    int basis_function_index, const std::vector<Point>& nodes, Point point,
    const std::vector<int>& node_indexes) {
    double h_x = nodes[node_indexes[1]].x - nodes[node_indexes[0]].x;
    double h_y = nodes[node_indexes[2]].y - nodes[node_indexes[0]].y;
    double h_z = nodes[node_indexes[4]].z - nodes[node_indexes[0]].z;

    double x1 = (nodes[node_indexes[1]].x - point.x) / h_x;
    double x2 = (point.x - nodes[node_indexes[0]].x) / h_x;

    double y1 = (nodes[node_indexes[2]].y - point.y) / h_y;
    double y2 = (point.y - nodes[node_indexes[0]].y) / h_y;

    double z1 = (nodes[node_indexes[4]].z - point.z) / h_z;
    double z2 = (point.z - nodes[node_indexes[0]].z) / h_z;

    switch (basis_function_index) {
        case 0:
            return x1 * y1 * z1;
        case 1:
            return x2 * y1 * z1;
        case 2:
            return x1 * y2 * z1;
        case 3:
            return x2 * y2 * z1;
        case 4:
            return x1 * y1 * z2;
        case 5:
            return x2 * y1 * z2;
        case 6:
            return x1 * y2 * z2;
        case 7:
            return x2 * y2 * z2;
        default:
            return 0.0;
    }
}

double BasisFunctions::getLinearBasisFunctionForPyramide(
    int basis_function_index, const std::vector<Point>& nodes, Point point,
    const std::vector<int>& node_indexes) {
    double xi = 0.0;
    double eta = 0.0;
    double theta = 0.0;

    calculateLocalCoordinates(point, nodes[node_indexes[0]],
                              nodes[node_indexes[1]], nodes[node_indexes[2]],
                              nodes[node_indexes[3]], nodes[node_indexes[4]],
                              xi, eta, theta);

    double xi1 = 1 - xi;
    double xi2 = xi;

    double eta1 = 1 - eta;
    double eta2 = eta;

    double theta1 = 1 - theta;
    double theta2 = theta;

    switch (basis_function_index) {
        case 0:
            return xi1 * eta1 * theta1;
        case 1:
            return xi2 * eta1 * theta1;
        case 2:
            return xi1 * eta2 * theta1;
        case 3:
            return xi2 * eta2 * theta1;
        case 4:
            return theta2;
        default:
            return 0.0;
    }
}

std::vector<double> BasisFunctions::getDerivativeLinearBasisFunctionForPyramide(
    int basis_function_index, const std::vector<Point>& nodes, Point point,
    const std::vector<int>& node_indexes) {
    double xi = 0.0;
    double eta = 0.0;
    double theta = 0.0;

    calculateLocalCoordinates(point, nodes[node_indexes[0]],
                              nodes[node_indexes[1]], nodes[node_indexes[2]],
                              nodes[node_indexes[3]], nodes[node_indexes[4]],
                              xi, eta, theta);

    switch (basis_function_index) {
        case 0:
            return {-(1 - eta) * (1 - theta), -(1 - xi) * (1 - theta),
                    -(1 - xi) * (1 - eta)};
        case 1:
            return {(1 - eta) * (1 - theta), -xi * (1 - theta),
                    -xi * (1 - eta)};
        case 2:
            return {-eta * (1 - theta), (1 - xi) * (1 - theta),
                    -(1 - xi) * eta};
        case 3:
            return {eta * (1 - theta), xi * (1 - theta), -xi * eta};
        case 4:
            return {0.0, 0.0, 1.0};
        default:
            return {0.0, 0.0, 0.0};
    }
}

double BasisFunctions::getLinearBasisFunctionForTetrahedron(
    int basis_function_index, const std::vector<Point>& nodes, Point point,
    const std::vector<int>& node_indexes) {
    std::vector<std::vector<double>> d(4, std::vector<double>(4));

#pragma unroll 4
    for (int j = 0; j < 4; j++) {
        const Point& v = nodes[node_indexes[j]];
        d[0][j] = 1.0;
        d[1][j] = v.x;
        d[2][j] = v.y;
        d[3][j] = v.z;
    }

    std::vector<std::vector<double>> inverted_d(4, std::vector<double>(4));

    calculateInvertedMatrix(d, inverted_d);

    return inverted_d[basis_function_index][0] +
           (inverted_d[basis_function_index][1] * point.x) +
           (inverted_d[basis_function_index][2] * point.y) +
           (inverted_d[basis_function_index][3] * point.z);
}