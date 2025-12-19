#ifndef BASIS_FUNCTIONS_H
#define BASIS_FUNCTIONS_H

#include "../include/fem.h"

class BasisFunctions {
   public:
    static void calculateInvertedMatrix(
        const std::vector<std::vector<double>>& a,
        std::vector<std::vector<double>>& inverted_a);

    static void calculateLocalCoordinates(Point physical_point, Point node_0,
                                          Point node_1, Point node_2,
                                          Point node_3, Point vertex,
                                          double& ksi_parameter,
                                          double& eta_parameter,
                                          double& tetta_parameter);

    static double getLinearBasisFunctionForCube(
        int basis_function_index, const std::vector<Point>& nodes, Point point,
        const std::vector<int>& node_indexes);

    static double getLinearBasisFunctionForPyramide(
        int basis_function_index, const std::vector<Point>& nodes, Point point,
        const std::vector<int>& node_indexes);

    static double getLinearBasisFunctionForTetrahedron(
        int basis_function_index, const std::vector<Point>& nodes, Point point,
        const std::vector<int>& node_indexes);
};

#endif