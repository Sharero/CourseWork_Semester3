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

int main() {
    FEM fem;

    fem.generateGrid();
    fem.generateNodes();
    fem.generateFiniteElements();
    fem.generateBoundaryConditions();

    fem.printNodesInfoToFile(NODES_OUTPUT_FILE_NAME.data());
    fem.printFiniteElementsInfoToFile(FINITE_ELEMENTS_OUTPUT_FILE_NAME.data());
    fem.printBoundaryConditionsInfoToFile(
        FIRST_BOUNDARY_CONDITIONS_OUTPUT_FILE_NAME.data());

    fem.generatePortrait();

    FEM::resetLocalMatricesOutputFile(LOCAL_MATRICES_OUTPUT_FILE_NAME.data());
    fem.calculateLocalComponents(0);

    fem.printBasisFunctionsDeltaPropertyToFile(
        DELTA_PROPERTY_OUTPUT_FILE_NAME.data());
}