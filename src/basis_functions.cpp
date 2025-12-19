#include "../include/basis_functions.h"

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

double BasisFunctions::getLinearBasisFunctionForTetrahedron(
    int basis_function_index, const std::vector<Point>& nodes, Point point,
    const std::vector<int>& node_indexes) {
    switch (basis_function_index) {
        case 0:
            return 0.0;
        case 1:
            return 0.0;
        case 2:
            return 0.0;
        case 3:
            return 0.0;
        default:
            return 0.0;
    }
}