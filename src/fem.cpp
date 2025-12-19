#include "../include/fem.h"

#include <array>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

#include "../include/basis_functions.h"

constexpr int ID_WIDTH = 6;
constexpr int VALUE_WIDTH = 12;
constexpr int LINE_WIDTH = ID_WIDTH + (3 * VALUE_WIDTH);
constexpr int NODE_WIDTH = 6;
constexpr int CONNECTION_LINE_WIDTH = 50;

constexpr auto CONNECTIONS_OUTPUT_FILE_NAME =
    std::to_array("./output/connections.txt");

double FEM::calculateU(Point point) {
    return 1 + (point.x * 0);
}

void FEM::generateGrid() {
    grid_x = {0, 0.5, 1};
    grid_y = {0, 0.5, 1};
    grid_z = {0, 1, 1.5, 2};
}

void FEM::generateNodes() {
    nodes.push_back({grid_x[0], grid_y[0], grid_z[0]});
    nodes.push_back({grid_x[2], grid_y[0], grid_z[0]});
    nodes.push_back({grid_x[0], grid_y[2], grid_z[0]});
    nodes.push_back({grid_x[2], grid_y[2], grid_z[0]});

    nodes.push_back({grid_x[0], grid_y[0], grid_z[1]});
    nodes.push_back({grid_x[2], grid_y[0], grid_z[1]});
    nodes.push_back({grid_x[0], grid_y[2], grid_z[1]});
    nodes.push_back({grid_x[2], grid_y[2], grid_z[1]});

    nodes.push_back({grid_x[1], grid_y[1], grid_z[2]});

    nodes.push_back({grid_x[0], grid_y[0], grid_z[3]});
    nodes.push_back({grid_x[2], grid_y[0], grid_z[3]});
    nodes.push_back({grid_x[0], grid_y[2], grid_z[3]});
    nodes.push_back({grid_x[2], grid_y[2], grid_z[3]});

    nodes_count = nodes.size();
}

void FEM::generateFiniteElements() {
    finite_elements.push_back({0, 1, 2, 3, 4, 5, 6, 7});

    finite_elements.push_back({4, 5, 6, 7, 8});

    // Передняя грань
    finite_elements.push_back({4, 9, 10, 8});
    finite_elements.push_back({4, 10, 5, 8});

    // Правая грань
    finite_elements.push_back({5, 10, 12, 8});
    finite_elements.push_back({5, 12, 7, 8});

    // Задняя грань
    finite_elements.push_back({7, 12, 11, 8});
    finite_elements.push_back({7, 11, 6, 8});

    // Левая грань
    finite_elements.push_back({6, 11, 9, 8});
    finite_elements.push_back({6, 9, 4, 8});

    // Верхняя грань
    finite_elements.push_back({9, 10, 12, 8});
    finite_elements.push_back({9, 12, 11, 8});

    finite_elements_count = finite_elements.size();
}

void FEM::generateBoundaryConditions() {
    const std::vector<int> boundary_vertex_indexes = {0, 1, 2, 3,  4,  5,
                                                      6, 7, 9, 10, 11, 12};

#pragma unroll 4
    for (const auto index : boundary_vertex_indexes) {
        const double boundary_value = calculateU(nodes[index]);
        first_boundary_condition_nodes.emplace_back(index, boundary_value);
    }
}

void FEM::generatePortrait() {
    std::size_t lower_triangle_size = 0;

    std::vector<std::set<int>> connections(nodes_count);

    for (int i = 0; i < finite_elements_count; i++) {
        const auto node_indexes = finite_elements[i];
        for (int index_1 : node_indexes) {
#pragma unroll 4
            for (int index_2 : node_indexes) {
                if (index_1 < index_2) {
                    connections[index_1].insert(index_2);
                }
            }
        }
    }

#pragma unroll 4
    for (int i = 0; i < nodes_count; i++) {
        lower_triangle_size += connections[i].size();
    }

    printConnectionsInfoToFile(CONNECTIONS_OUTPUT_FILE_NAME.data(),
                               connections);

    slae.setSlaeSize(nodes_count);

    slae.allocateMemory(lower_triangle_size);

    slae.setIndexArrays(connections);
}

void FEM::calculateLocalComponents(int index_of_finite_element) {
    const std::size_t number_of_finite_element_vertices =
        finite_elements[index_of_finite_element].size();

    stiffness_matrix_local.resize(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    mass_matrix_local.resize(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    right_part_local.resize(number_of_finite_element_vertices);

    for (int i = 0; i < number_of_finite_element_vertices; i++) {
#pragma unroll 4
        for (int j = i; j < number_of_finite_element_vertices; j++) {
            // stiffness_matrix_local[i][j] =
            //     lambda * Integrator::integrateForStiffnessMatrix(
            //                  nodes, finite_elements,
            //                  std::make_tuple(index_of_finite_element, i, j));

            // mass_matrix_local[i][j] =
            //     gamma * Integrator::integrateForMassMatrix(
            //                 nodes, finite_elements,
            //                 std::make_tuple(index_of_finite_element, i, j));

            stiffness_matrix_local[j][i] = stiffness_matrix_local[i][j];
            mass_matrix_local[j][i] = mass_matrix_local[i][j];
        }
    }

#pragma unroll 4
    for (int i = 0; i < number_of_finite_element_vertices; i++) {
        right_part_local[i] = 0.0;
    }

    // #pragma unroll 4
    //     for (int i = 0; i < number_of_finite_element_vertices; i++) {
    //         right_part_local[i] = Integrator::integrateForRightPartVector(
    //             nodes, finite_elements,
    //             std::make_tuple(index_of_finite_element, i));
    //     }
}

void FEM::printNodesInfoToFile(const char* file_name) {
    std::ofstream nodes_output_file(file_name);

    nodes_output_file << std::fixed << std::setprecision(3);
    nodes_output_file << "#" << std::setw(27) << "Nodes list\n";
    nodes_output_file
        << "# -------------------------------------------------\n";
    nodes_output_file << "# ID" << std::setw(12) << "X" << std::setw(12) << "Y"
                      << std::setw(12) << "Z" << '\n';
    nodes_output_file
        << "# -------------------------------------------------\n";

#pragma unroll 4
    for (std::size_t i = 0; i < nodes.size(); i++) {
        nodes_output_file << std::setw(4) << i << std::setw(12) << nodes[i].x
                          << std::setw(12) << nodes[i].y << std::setw(12)
                          << nodes[i].z << '\n';
    }

    nodes_output_file.close();
}

void FEM::printFiniteElementsInfoToFile(const char* file_name) {
    std::ofstream finite_elements_output_file(file_name);

    finite_elements_output_file << std::fixed << std::setprecision(3);

    finite_elements_output_file
        << "# " << std::setw(LINE_WIDTH - VALUE_WIDTH) << "Finite Elements List"
        << '\n'
        << "# " << std::string(LINE_WIDTH - 2, '-') << '\n'
        << "# " << std::setw(LINE_WIDTH - (2 * VALUE_WIDTH)) << "Cube" << '\n'
        << "# " << std::string(LINE_WIDTH - 2, '-') << '\n';

    finite_elements_output_file
        << "#" << std::setw(ID_WIDTH) << "ID" << std::setw(VALUE_WIDTH) << "X"
        << std::setw(VALUE_WIDTH) << "Y" << std::setw(VALUE_WIDTH) << "Z"
        << '\n'
        << "# " << std::string(LINE_WIDTH - 2, '-') << '\n';

#pragma unroll 4
    for (int index : finite_elements[0]) {
        const Point& p = nodes[index];

        finite_elements_output_file
            << std::setw(ID_WIDTH) << index << std::setw(VALUE_WIDTH) << p.x
            << std::setw(VALUE_WIDTH) << p.y << std::setw(VALUE_WIDTH) << p.z
            << '\n';
    }

    finite_elements_output_file
        << "# " << std::string(LINE_WIDTH - 2, '-') << '\n'
        << "# " << std::setw(LINE_WIDTH - (1.75 * VALUE_WIDTH)) << "Pyramide"
        << '\n'
        << "# " << std::string(LINE_WIDTH - 2, '-') << '\n';

    finite_elements_output_file
        << "#" << std::setw(ID_WIDTH) << "ID" << std::setw(VALUE_WIDTH) << "X"
        << std::setw(VALUE_WIDTH) << "Y" << std::setw(VALUE_WIDTH) << "Z"
        << '\n'
        << "# " << std::string(LINE_WIDTH - 2, '-') << '\n';

#pragma unroll 4
    for (int index : finite_elements[1]) {
        const Point& p = nodes[index];

        finite_elements_output_file
            << std::setw(ID_WIDTH) << index << std::setw(VALUE_WIDTH) << p.x
            << std::setw(VALUE_WIDTH) << p.y << std::setw(VALUE_WIDTH) << p.z
            << '\n';
    }

    for (int i = 2; i < finite_elements.size(); i++) {
        finite_elements_output_file
            << "# " << std::string(LINE_WIDTH - 2, '-') << '\n'
            << "# " << std::setw(LINE_WIDTH - (1.75 * VALUE_WIDTH))
            << "Tetrahedron " << i - 1 << '\n'
            << "# " << std::string(LINE_WIDTH - 2, '-') << '\n';

        finite_elements_output_file
            << "#" << std::setw(ID_WIDTH) << "ID" << std::setw(VALUE_WIDTH)
            << "X" << std::setw(VALUE_WIDTH) << "Y" << std::setw(VALUE_WIDTH)
            << "Z" << '\n'
            << "# " << std::string(LINE_WIDTH - 2, '-') << '\n';
#pragma unroll 4
        for (int index : finite_elements[i]) {
            const Point& p = nodes[index];

            finite_elements_output_file
                << std::setw(ID_WIDTH) << index << std::setw(VALUE_WIDTH) << p.x
                << std::setw(VALUE_WIDTH) << p.y << std::setw(VALUE_WIDTH)
                << p.z << '\n';
        }
    }

    finite_elements_output_file.close();
}

void FEM::printBoundaryConditionsInfoToFile(const char* file_name) {
    std::ofstream first_boundary_conditions_output_file(file_name);

    first_boundary_conditions_output_file << std::fixed << std::setprecision(3);
    first_boundary_conditions_output_file << "#" << std::setw(35)
                                          << "First Boundary Conditions list\n";
    first_boundary_conditions_output_file
        << "# -------------------------------------------------\n";
    first_boundary_conditions_output_file << "# ID" << std::setw(12) << "value"
                                          << '\n';
    first_boundary_conditions_output_file
        << "# -------------------------------------------------\n";

#pragma unroll 4
    for (const auto boundary : first_boundary_condition_nodes) {
        first_boundary_conditions_output_file << std::setw(4) << boundary.first
                                              << std::setw(12)
                                              << boundary.second << '\n';
    }

    first_boundary_conditions_output_file.close();
}

void FEM::printConnectionsInfoToFile(
    const char* file_name, const std::vector<std::set<int>>& connections) {
    std::ofstream connections_output_file(file_name);

    connections_output_file << "# "
                            << std::setw(LINE_WIDTH - (1.5 * VALUE_WIDTH))
                            << "Connections List" << '\n'
                            << "# " << std::string(LINE_WIDTH - 2, '-') << '\n'
                            << "# " << std::setw(NODE_WIDTH - 2) << "Node"
                            << " | Connected nodes (upper triangle)\n"
                            << "# " << std::string(LINE_WIDTH - 2, '-') << '\n';

    for (std::size_t i = 0; i < connections.size(); ++i) {
        connections_output_file << std::setw(NODE_WIDTH) << i << " |";

        if (!connections[i].empty()) {
            connections_output_file << ' ';
        }

        bool first = true;
#pragma unroll 4
        for (int j : connections[i]) {
            if (!first) {
                connections_output_file << ' ';
            }
            connections_output_file << j;
            first = false;
        }

        connections_output_file << '\n';
    }

    connections_output_file.close();
}

void FEM::printBasisFunctionsDeltaPropertyToFile(const char* file_name) {
    std::ofstream delta_property_output_file(file_name);

    delta_property_output_file << std::fixed << std::setprecision(3);

    constexpr int id_width = 4;
    constexpr int value_width = 12;

    constexpr int table_width =
        id_width + (3 * value_width) + (8 * value_width);

    constexpr int title_width = (7 * LINE_WIDTH) / 4;
    constexpr int cube_width = (29 * LINE_WIDTH) / 20;
    constexpr std::size_t dash_width = ((13 * LINE_WIDTH) / 4) - 2;

    delta_property_output_file << "# " << std::setw(title_width)
                               << "Basis Function Values List" << '\n'
                               << "# " << std::string(dash_width, '-') << '\n'
                               << "# " << std::setw(cube_width) << "Cube"
                               << '\n'
                               << "# " << std::string(dash_width, '-') << '\n';

    delta_property_output_file
        << "#" << std::setw(id_width) << "ID" << std::setw(value_width) << "X"
        << std::setw(value_width) << "Y" << std::setw(value_width) << "Z";

#pragma unroll 4
    for (int k = 0; k < 8; ++k) {
        delta_property_output_file << std::setw(value_width)
                                   << ("Psi " + std::to_string(k + 1));
    }

    delta_property_output_file << '\n'
                               << "# " << std::string(dash_width, '-') << '\n';

#pragma unroll 4
    for (std::size_t i = 0; i < finite_elements[0].size(); ++i) {
        const int node_id = finite_elements[0][i];
        const Point& p = nodes[node_id];

        delta_property_output_file
            << std::setw(id_width) << node_id << std::setw(value_width) << p.x
            << std::setw(value_width) << p.y << std::setw(value_width) << p.z;

#pragma unroll 4
        for (int k = 0; k < 8; ++k) {
            delta_property_output_file
                << std::setw(value_width)
                << BasisFunctions::getLinearBasisFunctionForCube(
                       k, nodes, p, finite_elements[0]);
        }

        delta_property_output_file << '\n';
    }

    delta_property_output_file << "# " << std::string(dash_width, '-') << '\n'
                               << "# " << std::setw(cube_width) << "Pyramide"
                               << '\n'
                               << "# " << std::string(dash_width, '-') << '\n';

    delta_property_output_file
        << "#" << std::setw(id_width) << "ID" << std::setw(value_width) << "X"
        << std::setw(value_width) << "Y" << std::setw(value_width) << "Z";

#pragma unroll 4
    for (int k = 0; k < 5; ++k) {
        delta_property_output_file << std::setw(value_width)
                                   << ("Psi " + std::to_string(k + 1));
    }

    delta_property_output_file << '\n'
                               << "# " << std::string(dash_width, '-') << '\n';

#pragma unroll 4
    for (int node_id : finite_elements[1]) {
        const Point& p = nodes[node_id];

        delta_property_output_file
            << std::setw(id_width) << node_id << std::setw(value_width) << p.x
            << std::setw(value_width) << p.y << std::setw(value_width) << p.z;

#pragma unroll 4
        for (int k = 0; k < 5; ++k) {
            delta_property_output_file
                << std::setw(value_width)
                << BasisFunctions::getLinearBasisFunctionForPyramide(
                       k, nodes, p, finite_elements[1]);
        }

        delta_property_output_file << '\n';
    }

    for (int i = 2; i < finite_elements.size(); i++) {
        delta_property_output_file
            << "# " << std::string(dash_width, '-') << '\n'
            << "# " << std::setw(cube_width) << "Tetrahedron " << i - 1 << '\n';

        delta_property_output_file << "# " << std::string(dash_width, '-')
                                   << '\n';
        delta_property_output_file
            << "#" << std::setw(ID_WIDTH) << "ID" << std::setw(VALUE_WIDTH)
            << "X" << std::setw(VALUE_WIDTH) << "Y" << std::setw(VALUE_WIDTH)
            << "Z";

#pragma unroll 4
        for (int k = 0; k < 4; ++k) {
            delta_property_output_file << std::setw(value_width)
                                       << ("Psi " + std::to_string(k + 1));
        }

        delta_property_output_file << '\n'
                                   << "# " << std::string(dash_width, '-')
                                   << '\n';

#pragma unroll 4
        for (int index : finite_elements[i]) {
            const Point& p = nodes[index];

            delta_property_output_file
                << std::setw(ID_WIDTH) << index << std::setw(VALUE_WIDTH) << p.x
                << std::setw(VALUE_WIDTH) << p.y << std::setw(VALUE_WIDTH)
                << p.z;

#pragma unroll 4
            for (int k = 0; k < 4; ++k) {
                delta_property_output_file
                    << std::setw(value_width)
                    << BasisFunctions::getLinearBasisFunctionForTetrahedron(
                           k, nodes, p, finite_elements[i]);
            }

            delta_property_output_file << '\n';
        }
    }

    delta_property_output_file.close();
}