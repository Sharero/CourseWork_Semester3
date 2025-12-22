#include <array>

#include "../include/fem.h"

constexpr auto NODES_OUTPUT_FILE_NAME = std::to_array("./output/nodes.txt");

constexpr auto FINITE_ELEMENTS_OUTPUT_FILE_NAME =
    std::to_array("./output/finite_elements.txt");

constexpr auto FIRST_BOUNDARY_CONDITIONS_OUTPUT_FILE_NAME =
    std::to_array("./output/first_boundary_conditions.txt");

constexpr auto DELTA_PROPERTY_OUTPUT_FILE_NAME =
    std::to_array("./output/delta_property.txt");

constexpr auto LOCAL_MATRICES_OUTPUT_FILE_NAME =
    std::to_array("./output/local_matrices.txt");

constexpr auto RESULT_OUTPUT_FILE_NAME = std::to_array("./output/result.txt");

int main() {
    std::vector<Point> evaluation_points = {{0.5, 0.5, 0.5},
                                            {0.5, 0.5, 1.25},
                                            {0.5, 0.5, 2},
                                            {0, 0.5, 1.5},
                                            {1, 0.5, 1.5}};

    FEM fem;

    fem.generateGrid();
    fem.generateNodes();
    fem.generateFiniteElements();
    fem.generateBoundaryConditions();

    fem.solveFEM();

    fem.printNodesInfoToFile(NODES_OUTPUT_FILE_NAME.data());
    fem.printFiniteElementsInfoToFile(FINITE_ELEMENTS_OUTPUT_FILE_NAME.data());
    fem.printBoundaryConditionsInfoToFile(
        FIRST_BOUNDARY_CONDITIONS_OUTPUT_FILE_NAME.data());
    fem.printBasisFunctionsDeltaPropertyToFile(
        DELTA_PROPERTY_OUTPUT_FILE_NAME.data());
    fem.printResultInfoToFile(RESULT_OUTPUT_FILE_NAME.data(),
                              evaluation_points);
}