#include <array>

#include "../include/fem.h"

constexpr auto NODES_OUTPUT_FILE_NAME = std::to_array("./output/nodes.txt");

constexpr auto FINITE_ELEMENTS_OUTPUT_FILE_NAME =
    std::to_array("./output/finite_elements.txt");

constexpr auto FIRST_BOUNDARY_CONDITIONS_OUTPUT_FILE_NAME =
    std::to_array("./output/first_boundary_conditions.txt");

constexpr auto DELTA_PROPERTY_OUTPUT_FILE_NAME =
    std::to_array("./output/delta_property.txt");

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

    fem.printBasisFunctionsDeltaPropertyToFile(
        DELTA_PROPERTY_OUTPUT_FILE_NAME.data());
}