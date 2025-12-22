#include "../include/fem.h"

#include <array>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "../include/basis_functions.h"
#include "../include/integrator.h"

constexpr int ID_WIDTH = 6;
constexpr int VALUE_WIDTH = 12;
constexpr int LINE_WIDTH = ID_WIDTH + (3 * VALUE_WIDTH);
constexpr int NODE_WIDTH = 6;
constexpr int CONNECTION_LINE_WIDTH = 50;

constexpr auto CONNECTIONS_OUTPUT_FILE_NAME =
    std::to_array("./output/connections.txt");

constexpr auto LOCAL_MATRICES_OUTPUT_FILE_NAME =
    std::to_array("./output/local_matrices.txt");

int FEM::calculateEta(int i) {
    return ((i - 1) % 2);
}

int FEM::calculateNu(int i) {
    return (((i - 1) / 2) % 2);
}

int FEM::calculateGamma(int i) {
    return ((i - 1) / 4);
}

double FEM::calculateU(Point point) {
    // return 1 + (point.x * 0);
    // return point.x;
    // return point.x + point.y;
    return (point.x * point.x) + (point.y * point.y) + (point.z * point.z);
    // return point.x * point.x;
}

double FEM::calculateF(Point point) {
    // return 0 + (point.x * 0);
    // return 1 + (point.x * 0);
    // return point.x + (point.x * 0);
    // return point.x + point.y;
    // return point.x + point.y + point.z;
    // return point.x * point.x;
    return -6.0 + (point.x * point.x) + (point.y * point.y) +
           (point.z * point.z);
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

void FEM::calculateLocalMatrices(ELEMENT_TYPE element_type,
                                 int index_of_finite_element) {
    switch (element_type) {
        case ELEMENT_TYPE::Cube:
            calculateLocalMatricesForCube(index_of_finite_element);
            break;
        case ELEMENT_TYPE::Pyramide:
            calculateLocalMatricesForPyramide(index_of_finite_element);
            break;
        case ELEMENT_TYPE::Tetrahedron:
            calculateLocalMatricesForTetrahedron(index_of_finite_element);
            break;
        default:
            return;
    }
}

void FEM::calculateLocalRightPartVector(ELEMENT_TYPE element_type,
                                        int index_of_finite_element) {
    switch (element_type) {
        case ELEMENT_TYPE::Cube:
            calculateLocalRightPartVectorForCube(index_of_finite_element);
            break;
        case ELEMENT_TYPE::Pyramide:
            calculateLocalRightPartVectorForPyramide(index_of_finite_element);
            break;
        case ELEMENT_TYPE::Tetrahedron:
            calculateLocalRightPartVectorForTetrahedron(
                index_of_finite_element);
            break;
        default:
            return;
    }
}

void FEM::calculateLocalMatricesForCube(int index_of_finite_element) {
    const auto finite_element_indecies =
        finite_elements[index_of_finite_element];

    const std::size_t number_of_finite_element_vertices =
        finite_elements[index_of_finite_element].size();

    stiffness_matrix_local.resize(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    mass_matrix_local.resize(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    double h_x = nodes[finite_element_indecies[1]].x -
                 nodes[finite_element_indecies[0]].x;
    double h_y = nodes[finite_element_indecies[2]].y -
                 nodes[finite_element_indecies[0]].y;
    double h_z = nodes[finite_element_indecies[4]].z -
                 nodes[finite_element_indecies[0]].z;

    double m_1_coefficient = 1.0 / 6.0;
    double g_x_coefficient = 1.0 / h_x;
    double g_y_coefficient = 1.0 / h_y;
    double g_z_coefficient = 1.0 / h_z;

    std::vector<std::vector<double>> g_1 = {{1.0, -1.0}, {-1.0, 1.0}};

    std::vector<std::vector<double>> m_1 = {
        {2.0 * m_1_coefficient, 1.0 * m_1_coefficient},
        {1.0 * m_1_coefficient, 2.0 * m_1_coefficient}};

    std::vector<std::vector<double>> g_x = {
        {g_1[0][0] * g_x_coefficient, g_1[0][1] * g_x_coefficient},
        {g_1[1][0] * g_x_coefficient, g_1[1][1] * g_x_coefficient}};

    std::vector<std::vector<double>> g_y = {
        {g_1[0][0] * g_y_coefficient, g_1[0][1] * g_y_coefficient},
        {g_1[1][0] * g_y_coefficient, g_1[1][1] * g_y_coefficient}};

    std::vector<std::vector<double>> g_z = {
        {g_1[0][0] * g_z_coefficient, g_1[0][1] * g_z_coefficient},
        {g_1[1][0] * g_z_coefficient, g_1[1][1] * g_z_coefficient}};

    std::vector<std::vector<double>> m_x = {{m_1[0][0] * h_x, m_1[0][1] * h_x},
                                            {m_1[1][0] * h_x, m_1[1][1] * h_x}};

    std::vector<std::vector<double>> m_y = {{m_1[0][0] * h_y, m_1[0][1] * h_y},
                                            {m_1[1][0] * h_y, m_1[1][1] * h_y}};

    std::vector<std::vector<double>> m_z = {{m_1[0][0] * h_z, m_1[0][1] * h_z},
                                            {m_1[1][0] * h_z, m_1[1][1] * h_z}};

    for (int i = 0; i < number_of_finite_element_vertices; i++) {
#pragma unroll 4
        for (int j = 0; j < number_of_finite_element_vertices; j++) {
            stiffness_matrix_local[i][j] =
                lambda *
                (g_x[calculateEta(i + 1)][calculateEta(j + 1)] *
                     m_y[calculateNu(i + 1)][calculateNu(j + 1)] *
                     m_z[calculateGamma(i + 1)][calculateGamma(j + 1)] +
                 m_x[calculateEta(i + 1)][calculateEta(j + 1)] *
                     g_y[calculateNu(i + 1)][calculateNu(j + 1)] *
                     m_z[calculateGamma(i + 1)][calculateGamma(j + 1)] +
                 m_x[calculateEta(i + 1)][calculateEta(j + 1)] *
                     m_y[calculateNu(i + 1)][calculateNu(j + 1)] *
                     g_z[calculateGamma(i + 1)][calculateGamma(j + 1)]);

            mass_matrix_local[i][j] =
                gamma * m_x[calculateEta(i + 1)][calculateEta(j + 1)] *
                m_y[calculateNu(i + 1)][calculateNu(j + 1)] *
                m_z[calculateGamma(i + 1)][calculateGamma(j + 1)];
        }
    }
}

void FEM::calculateLocalRightPartVectorForCube(int index_of_finite_element) {
    const auto finite_element_indecies =
        finite_elements[index_of_finite_element];

    const std::size_t number_of_finite_element_vertices =
        finite_elements[index_of_finite_element].size();

    std::vector<std::vector<double>> mass_matrix_local_temp;

    mass_matrix_local_temp.resize(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    right_part_local.resize(number_of_finite_element_vertices);

    double h_x = nodes[finite_element_indecies[1]].x -
                 nodes[finite_element_indecies[0]].x;
    double h_y = nodes[finite_element_indecies[2]].y -
                 nodes[finite_element_indecies[0]].y;
    double h_z = nodes[finite_element_indecies[4]].z -
                 nodes[finite_element_indecies[0]].z;

    double m_1_coefficient = 1.0 / 6.0;

    std::vector<std::vector<double>> m_1 = {
        {2.0 * m_1_coefficient, 1.0 * m_1_coefficient},
        {1.0 * m_1_coefficient, 2.0 * m_1_coefficient}};

    std::vector<std::vector<double>> m_x = {{m_1[0][0] * h_x, m_1[0][1] * h_x},
                                            {m_1[1][0] * h_x, m_1[1][1] * h_x}};

    std::vector<std::vector<double>> m_y = {{m_1[0][0] * h_y, m_1[0][1] * h_y},
                                            {m_1[1][0] * h_y, m_1[1][1] * h_y}};

    std::vector<std::vector<double>> m_z = {{m_1[0][0] * h_z, m_1[0][1] * h_z},
                                            {m_1[1][0] * h_z, m_1[1][1] * h_z}};

    for (int i = 0; i < number_of_finite_element_vertices; i++) {
#pragma unroll 4
        for (int j = 0; j < number_of_finite_element_vertices; j++) {
            mass_matrix_local_temp[i][j] =
                m_x[calculateEta(i + 1)][calculateEta(j + 1)] *
                m_y[calculateNu(i + 1)][calculateNu(j + 1)] *
                m_z[calculateGamma(i + 1)][calculateGamma(j + 1)];
        }
    }

#pragma unroll 4
    for (int i = 0; i < number_of_finite_element_vertices; i++) {
        right_part_local[i] = 0.0;
    }

    for (int i = 0; i < number_of_finite_element_vertices; i++) {
#pragma unroll 4
        for (int j = 0; j < number_of_finite_element_vertices; j++) {
            right_part_local[i] +=
                calculateF(nodes[finite_element_indecies[i]]) *
                mass_matrix_local_temp[i][j];
        }
    }
}

void FEM::calculateLocalMatricesForPyramide(int index_of_finite_element) {
    const auto finite_element_indecies =
        finite_elements[index_of_finite_element];

    const std::size_t number_of_finite_element_vertices =
        finite_elements[index_of_finite_element].size();

    stiffness_matrix_local.resize(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    mass_matrix_local.resize(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    stiffness_matrix_local =
        Integrator::integrateForLocalStiffnessMatrixForPyramide(
            nodes, finite_element_indecies);

    mass_matrix_local = Integrator::integrateForLocalMassMatrixForPyramide(
        nodes, finite_element_indecies);
}

void FEM::calculateLocalRightPartVectorForPyramide(
    int index_of_finite_element) {
    const auto finite_element_indecies =
        finite_elements[index_of_finite_element];

    const std::size_t number_of_finite_element_vertices =
        finite_elements[index_of_finite_element].size();

    right_part_local.resize(number_of_finite_element_vertices);

    std::vector<std::vector<double>> mass_matrix_local_temp;

    mass_matrix_local_temp.resize(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    mass_matrix_local_temp = Integrator::integrateForLocalMassMatrixForPyramide(
        nodes, finite_element_indecies);

#pragma unroll 4
    for (int i = 0; i < number_of_finite_element_vertices; i++) {
        right_part_local[i] = 0.0;
    }

    for (int i = 0; i < number_of_finite_element_vertices; i++) {
#pragma unroll 4
        for (int j = 0; j < number_of_finite_element_vertices; j++) {
            right_part_local[i] +=
                calculateF(nodes[finite_element_indecies[i]]) *
                mass_matrix_local_temp[i][j];
        }
    }
}

void FEM::calculateLocalMatricesForTetrahedron(int index_of_finite_element) {
    const auto finite_element_indecies =
        finite_elements[index_of_finite_element];

    const std::size_t number_of_finite_element_vertices =
        finite_elements[index_of_finite_element].size();

    stiffness_matrix_local.resize(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    mass_matrix_local.resize(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    std::vector<std::vector<double>> d(4, std::vector<double>(4));

#pragma unroll 4
    for (int j = 0; j < 4; j++) {
        const Point& v = nodes[finite_element_indecies[j]];
        d[0][j] = 1.0;
        d[1][j] = v.x;
        d[2][j] = v.y;
        d[3][j] = v.z;
    }

    double determinant_d = BasisFunctions::calculateDeterminant(d);
    double abs_determinant_d = std::abs(determinant_d);
    double stiffness_coefficient = 1.0 / 6.0;
    double mass_coefficient = 1.0 / 120.0;

    std::vector<std::vector<double>> inverted_d(4, std::vector<double>(4));

    BasisFunctions::calculateInvertedMatrix(d, inverted_d);

    std::vector<std::vector<double>> m_temp = {
        {2, 1, 1, 1}, {1, 2, 1, 1}, {1, 1, 2, 1}, {1, 1, 1, 2}};

    for (int i = 0; i < number_of_finite_element_vertices; i++) {
#pragma unroll 4
        for (int j = 0; j < number_of_finite_element_vertices; j++) {
            stiffness_matrix_local[i][j] =
                lambda * stiffness_coefficient * abs_determinant_d *
                (inverted_d[i][1] * inverted_d[j][1] +
                 inverted_d[i][2] * inverted_d[j][2] +
                 inverted_d[i][3] * inverted_d[j][3]);

            mass_matrix_local[i][j] =
                gamma * mass_coefficient * abs_determinant_d * m_temp[i][j];
        }
    }
}

void FEM::calculateLocalRightPartVectorForTetrahedron(
    int index_of_finite_element) {
    const auto finite_element_indecies =
        finite_elements[index_of_finite_element];

    const std::size_t number_of_finite_element_vertices =
        finite_elements[index_of_finite_element].size();

    std::vector<std::vector<double>> mass_matrix_local_temp;

    mass_matrix_local_temp.resize(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    std::vector<std::vector<double>> d(4, std::vector<double>(4));

#pragma unroll 4
    for (int j = 0; j < 4; j++) {
        const Point& v = nodes[finite_element_indecies[j]];
        d[0][j] = 1.0;
        d[1][j] = v.x;
        d[2][j] = v.y;
        d[3][j] = v.z;
    }

    double determinant_d = BasisFunctions::calculateDeterminant(d);
    double abs_determinant_d = std::abs(determinant_d);
    double mass_coefficient = 1.0 / 120.0;

    std::vector<std::vector<double>> m_temp = {
        {2, 1, 1, 1}, {1, 2, 1, 1}, {1, 1, 2, 1}, {1, 1, 1, 2}};

    for (int i = 0; i < number_of_finite_element_vertices; i++) {
#pragma unroll 4
        for (int j = 0; j < number_of_finite_element_vertices; j++) {
            mass_matrix_local_temp[i][j] =
                mass_coefficient * abs_determinant_d * m_temp[i][j];
        }
    }

    right_part_local.resize(number_of_finite_element_vertices);

#pragma unroll 4
    for (int i = 0; i < number_of_finite_element_vertices; i++) {
        right_part_local[i] = 0.0;
    }

    for (int i = 0; i < number_of_finite_element_vertices; i++) {
#pragma unroll 4
        for (int j = 0; j < number_of_finite_element_vertices; j++) {
            right_part_local[i] +=
                calculateF(nodes[finite_element_indecies[i]]) *
                mass_matrix_local_temp[i][j];
        }
    }
}

void FEM::calculateLocalComponents(int index_of_finite_element) {
    if (index_of_finite_element == 0) {
        calculateLocalMatrices(ELEMENT_TYPE::Cube, index_of_finite_element);
        calculateLocalRightPartVector(ELEMENT_TYPE::Cube,
                                      index_of_finite_element);
        printLocalMatricesInfoToFile(LOCAL_MATRICES_OUTPUT_FILE_NAME.data(),
                                     "Cube");
        testLocalComponents("Cube", index_of_finite_element);
        testLocalMassMatrixForCube(index_of_finite_element);
        testLocalStiffnessMatrixForCube(index_of_finite_element);
    } else if (index_of_finite_element == 1) {
        calculateLocalMatrices(ELEMENT_TYPE::Pyramide, index_of_finite_element);
        calculateLocalRightPartVector(ELEMENT_TYPE::Pyramide,
                                      index_of_finite_element);
        printLocalMatricesInfoToFile(LOCAL_MATRICES_OUTPUT_FILE_NAME.data(),
                                     "Pyramide");
        testLocalComponents("Pyramide", index_of_finite_element);
    } else {
        calculateLocalMatrices(ELEMENT_TYPE::Tetrahedron,
                               index_of_finite_element);
        calculateLocalRightPartVector(ELEMENT_TYPE::Tetrahedron,
                                      index_of_finite_element);
        printLocalMatricesInfoToFile(
            LOCAL_MATRICES_OUTPUT_FILE_NAME.data(),
            "Tetrahedron " + std::to_string(index_of_finite_element - 1));
        testLocalComponents(
            "Tetrahedron " + std::to_string(index_of_finite_element - 1),
            index_of_finite_element);
        testLocalMassMatrixForTetrahedron(index_of_finite_element);
        testLocalStiffnessMatrixForTetrahedron(index_of_finite_element);
    }
}

void FEM::assemblyGlobalComponents() {
    for (int i = 0; i < finite_elements_count; i++) {
        calculateLocalComponents(i);

        auto const node_indexes = finite_elements[i];

        for (int j = 0; j < node_indexes.size(); j++) {
#pragma unroll 4
            for (int k = 0; k < j; k++) {
                double const lower_triangle_element =
                    mass_matrix_local[j][k] + stiffness_matrix_local[j][k];

                if (node_indexes.at(j) > node_indexes.at(k)) {
                    slae.addLowerTriangleElement(
                        std::make_tuple(node_indexes.at(j), node_indexes.at(k),
                                        lower_triangle_element));
                } else {
                    slae.addLowerTriangleElement(
                        std::make_tuple(node_indexes.at(k), node_indexes.at(j),
                                        lower_triangle_element));
                }
            }

            slae.addDiagonalElement(
                node_indexes.at(j),
                mass_matrix_local[j][j] + stiffness_matrix_local[j][j]);

            slae.addRightPartElement(node_indexes.at(j), right_part_local[j]);
        }
    }
}

void FEM::solveFEM() {
    generatePortrait();

    resetLocalMatricesOutputFile(LOCAL_MATRICES_OUTPUT_FILE_NAME.data());
    assemblyGlobalComponents();

    slae.applyFirstBoundaryConditions(first_boundary_condition_nodes);

    slae.solveSLAE();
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

void FEM::resetLocalMatricesOutputFile(const char* file_name) {
    std::ofstream out(file_name, std::ios::trunc);
}

void FEM::printLocalMatricesInfoToFile(const char* file_name,
                                       const std::string& element_name) {
    std::ofstream local_matrices_output_file(file_name, std::ios::app);

    local_matrices_output_file << std::fixed << std::setprecision(3);

    constexpr int idx_width = 6;
    constexpr int value_width = 12;

    const std::size_t n = stiffness_matrix_local.size();

    auto print_separator = [&](std::size_t width) {
        local_matrices_output_file << "# " << std::string(width, '-') << '\n';
    };

    local_matrices_output_file << '\n';
    print_separator(idx_width + (n * value_width));

    local_matrices_output_file << "# Element type: " << element_name << '\n';
    local_matrices_output_file << "# Matrix size : " << n << " x " << n << '\n';

    print_separator(idx_width + (n * value_width));

    local_matrices_output_file << "# Local Stiffness Matrix\n";
    print_separator(idx_width + (n * value_width));

    local_matrices_output_file << "#" << std::setw(idx_width) << "i\\j";

#pragma unroll 4
    for (std::size_t j = 0; j < n; ++j) {
        local_matrices_output_file << std::setw(value_width) << j;
    }

    local_matrices_output_file << '\n';

    print_separator(idx_width + (n * value_width));

    for (std::size_t i = 0; i < n; ++i) {
        local_matrices_output_file << std::setw(idx_width) << i;

#pragma unroll 4
        for (std::size_t j = 0; j < n; ++j) {
            local_matrices_output_file << std::setw(value_width)
                                       << stiffness_matrix_local[i][j];
        }
        local_matrices_output_file << '\n';
    }

    print_separator(idx_width + (n * value_width));

    local_matrices_output_file << "# Local Mass Matrix\n";
    print_separator(idx_width + (n * value_width));

    local_matrices_output_file << "#" << std::setw(idx_width) << "i\\j";

#pragma unroll 4
    for (std::size_t j = 0; j < n; ++j) {
        local_matrices_output_file << std::setw(value_width) << j;
    }

    local_matrices_output_file << '\n';

    print_separator(idx_width + (n * value_width));

    for (std::size_t i = 0; i < n; ++i) {
        local_matrices_output_file << std::setw(idx_width) << i;
#pragma unroll 4
        for (std::size_t j = 0; j < n; ++j) {
            local_matrices_output_file << std::setw(value_width)
                                       << mass_matrix_local[i][j];
        }
        local_matrices_output_file << '\n';
    }

    print_separator(idx_width + (n * value_width));

    local_matrices_output_file << "# Local Right Part Vector\n";
    print_separator(idx_width + (n * value_width));

    local_matrices_output_file << "#";

#pragma unroll 4
    for (std::size_t j = 0; j < n; ++j) {
        local_matrices_output_file << std::setw(value_width) << j;
    }

    local_matrices_output_file << '\n';

    print_separator(idx_width + (n * value_width));

#pragma unroll 4
    for (std::size_t j = 0; j < n; ++j) {
        local_matrices_output_file << std::setw(value_width)
                                   << right_part_local[j];
    }
}

bool FEM::isMatrixSymmetric(const std::vector<std::vector<double>>& matrix,
                            double tol) {
    std::size_t n = matrix.size();
    for (std::size_t i = 0; i < n; ++i) {
#pragma unroll 4
        for (std::size_t j = 0; j < n; ++j) {
            if (std::abs(matrix[i][j] - matrix[j][i]) > tol) {
                return false;
            }
        }
    }
    return true;
}

void FEM::testLocalMassMatrixForCube(int index_of_finite_element) {
    const std::size_t number_of_finite_element_vertices =
        finite_elements[index_of_finite_element].size();

    std::vector<std::vector<double>> mass_matrix_by_formule(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    const auto finite_element_indecies =
        finite_elements[index_of_finite_element];

    double h_x = nodes[finite_element_indecies[1]].x -
                 nodes[finite_element_indecies[0]].x;
    double h_y = nodes[finite_element_indecies[2]].y -
                 nodes[finite_element_indecies[0]].y;
    double h_z = nodes[finite_element_indecies[4]].z -
                 nodes[finite_element_indecies[0]].z;

    std::vector<std::vector<double>> mass_matrix_temp = {
        {8, 4, 4, 2, 4, 2, 2, 1}, {4, 8, 2, 4, 2, 4, 1, 2},
        {4, 2, 8, 4, 2, 1, 4, 2}, {2, 4, 4, 8, 1, 2, 2, 4},
        {4, 2, 2, 1, 8, 4, 4, 2}, {2, 4, 1, 2, 4, 8, 2, 4},
        {2, 1, 4, 2, 4, 2, 8, 4}, {1, 2, 2, 4, 2, 4, 4, 8}};

    double coefficient = gamma * h_x * h_y * h_z / 216.0;

    for (int i = 0; i < number_of_finite_element_vertices; i++) {
#pragma unroll 4
        for (int j = 0; j < number_of_finite_element_vertices; j++) {
            mass_matrix_by_formule[i][j] = coefficient * mass_matrix_temp[i][j];
        }
    }

    for (std::size_t i = 0; i < number_of_finite_element_vertices; ++i) {
#pragma unroll 4
        for (std::size_t j = 0; j < number_of_finite_element_vertices; ++j) {
            if (std::abs(mass_matrix_local[i][j] -
                         mass_matrix_by_formule[j][i]) > 1e-5) {
                std::cout << "Local mass matrix for cube is incorrect" << "\n";
            }
        }
    }
}

void FEM::testLocalStiffnessMatrixForCube(int index_of_finite_element) {
    const std::size_t number_of_finite_element_vertices =
        finite_elements[index_of_finite_element].size();

    std::vector<std::vector<double>> stiffness_matrix_by_formule(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    const auto finite_element_indecies =
        finite_elements[index_of_finite_element];

    double h_x = nodes[finite_element_indecies[1]].x -
                 nodes[finite_element_indecies[0]].x;
    double h_y = nodes[finite_element_indecies[2]].y -
                 nodes[finite_element_indecies[0]].y;
    double h_z = nodes[finite_element_indecies[4]].z -
                 nodes[finite_element_indecies[0]].z;

    std::vector<std::vector<double>> stiffness_x = {
        {4, -4, 2, -2, 2, -2, 1, -1}, {-4, 4, -2, 2, -2, 2, -1, 1},
        {2, -2, 4, -4, 1, -1, 2, -2}, {-2, 2, -4, 4, -1, 1, -2, 2},
        {2, -2, 1, -1, 4, -4, 2, -2}, {-2, 2, -1, 1, -4, 4, -2, 2},
        {1, -1, 2, -2, 2, -2, 4, -4}, {-1, 1, -2, 2, -2, 2, -4, 4}};

    std::vector<std::vector<double>> stiffness_y = {
        {4, 2, -4, -2, 2, 1, -2, -1}, {2, 4, -2, -4, 1, 2, -1, -2},
        {-4, -2, 4, 2, -2, -1, 2, 1}, {-2, -4, 2, 4, -1, -2, 1, 2},
        {2, 1, -2, -1, 4, 2, -4, -2}, {1, 2, -1, -2, 2, 4, -2, -4},
        {-2, -1, 2, 1, -4, -2, 4, 2}, {-1, -2, 1, 2, -2, -4, 2, 4}};

    std::vector<std::vector<double>> stiffness_z = {
        {4, 2, 2, 1, -4, -2, -2, -1}, {2, 4, 1, 2, -2, -4, -1, -2},
        {2, 1, 4, 2, -2, -1, -4, -2}, {1, 2, 2, 4, -1, -2, -2, -4},
        {-4, -2, -2, -1, 4, 2, 2, 1}, {-2, -4, -1, -2, 2, 4, 1, 2},
        {-2, -1, -4, -2, 2, 1, 4, 2}, {-1, -2, -2, -4, 1, 2, 2, 4}};

    double coefficient = lambda * h_x * h_y * h_z / 36.0;

    for (int i = 0; i < number_of_finite_element_vertices; i++) {
#pragma unroll 4
        for (int j = 0; j < number_of_finite_element_vertices; j++) {
            stiffness_matrix_by_formule[i][j] =
                coefficient * (stiffness_x[i][j] / (h_x * h_x) +
                               stiffness_y[i][j] / (h_y * h_y) +
                               stiffness_z[i][j] / (h_z * h_z));
        }
    }

    for (std::size_t i = 0; i < number_of_finite_element_vertices; ++i) {
#pragma unroll 4
        for (std::size_t j = 0; j < number_of_finite_element_vertices; ++j) {
            if (std::abs(stiffness_matrix_local[i][j] -
                         stiffness_matrix_by_formule[j][i]) > 1e-5) {
                std::cout << "Local stiffness matrix for cube is incorrect"
                          << "\n";
            }
        }
    }
}

void FEM::testLocalMassMatrixForTetrahedron(int index_of_finite_element) {
    const std::size_t number_of_finite_element_vertices =
        finite_elements[index_of_finite_element].size();

    std::vector<std::vector<double>> mass_matrix_by_formule(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    const auto finite_element_indecies =
        finite_elements[index_of_finite_element];

    std::vector<std::vector<double>> d(4, std::vector<double>(4));

#pragma unroll 4
    for (int j = 0; j < 4; j++) {
        const Point& v = nodes[finite_element_indecies[j]];
        d[0][j] = 1.0;
        d[1][j] = v.x;
        d[2][j] = v.y;
        d[3][j] = v.z;
    }

    double determinant_d = BasisFunctions::calculateDeterminant(d);
    double abs_determinant_d = std::abs(determinant_d);
    double stiffness_coefficient = 1.0 / 6.0;
    double mass_coefficient = 1.0 / 120.0;

    std::vector<std::vector<double>> inverted_d(4, std::vector<double>(4));

    BasisFunctions::calculateInvertedMatrix(d, inverted_d);

    std::vector<std::vector<double>> m_temp = {
        {2, 1, 1, 1}, {1, 2, 1, 1}, {1, 1, 2, 1}, {1, 1, 1, 2}};

    for (int i = 0; i < number_of_finite_element_vertices; i++) {
#pragma unroll 4
        for (int j = 0; j < number_of_finite_element_vertices; j++) {
            mass_matrix_by_formule[i][j] =
                gamma * mass_coefficient * abs_determinant_d * m_temp[i][j];
        }
    }

    for (std::size_t i = 0; i < number_of_finite_element_vertices; ++i) {
#pragma unroll 4
        for (std::size_t j = 0; j < number_of_finite_element_vertices; ++j) {
            if (std::abs(mass_matrix_local[i][j] -
                         mass_matrix_by_formule[j][i]) > 1e-5) {
                std::cout << "Local mass matrix for tetrahedron " +
                                 std::to_string(index_of_finite_element - 1) +
                                 " incorrect"
                          << "\n";
                return;
            }
        }
    }
}

void FEM::testLocalStiffnessMatrixForTetrahedron(int index_of_finite_element) {
    const std::size_t number_of_finite_element_vertices =
        finite_elements[index_of_finite_element].size();

    std::vector<std::vector<double>> stiffness_matrix_by_formule(
        number_of_finite_element_vertices,
        std::vector<double>(number_of_finite_element_vertices));

    const auto finite_element_indecies =
        finite_elements[index_of_finite_element];

    std::vector<std::vector<double>> d(4, std::vector<double>(4));

#pragma unroll 4
    for (int j = 0; j < 4; j++) {
        const Point& v = nodes[finite_element_indecies[j]];
        d[0][j] = 1.0;
        d[1][j] = v.x;
        d[2][j] = v.y;
        d[3][j] = v.z;
    }

    double determinant_d = BasisFunctions::calculateDeterminant(d);
    double abs_determinant_d = std::abs(determinant_d);
    double stiffness_coefficient = 1.0 / 6.0;

    std::vector<std::vector<double>> inverted_d(4, std::vector<double>(4));

    BasisFunctions::calculateInvertedMatrix(d, inverted_d);

    std::vector<std::vector<double>> m_temp = {
        {2, 1, 1, 1}, {1, 2, 1, 1}, {1, 1, 2, 1}, {1, 1, 1, 2}};

    for (int i = 0; i < number_of_finite_element_vertices; i++) {
#pragma unroll 4
        for (int j = 0; j < number_of_finite_element_vertices; j++) {
            stiffness_matrix_by_formule[i][j] =
                lambda * stiffness_coefficient * abs_determinant_d *
                (inverted_d[i][1] * inverted_d[j][1] +
                 inverted_d[i][2] * inverted_d[j][2] +
                 inverted_d[i][3] * inverted_d[j][3]);
        }
    }

    for (std::size_t i = 0; i < number_of_finite_element_vertices; ++i) {
#pragma unroll 4
        for (std::size_t j = 0; j < number_of_finite_element_vertices; ++j) {
            if (std::abs(stiffness_matrix_local[i][j] -
                         stiffness_matrix_by_formule[j][i]) > 1e-5) {
                std::cout << "Local stiffness matrix for tetrahedron " +
                                 std::to_string(index_of_finite_element - 1) +
                                 " is incorrect"
                          << "\n";
                return;
            }
        }
    }
}

void FEM::testLocalComponents(const std::string& finite_element_name,
                              int finite_element_index) const {
    const std::size_t number_of_finite_element_vertices =
        mass_matrix_local.size();

    if (!isMatrixSymmetric(mass_matrix_local, 1e-5)) {
        std::cout << "Mass matrix not symmetric at " + finite_element_name
                  << "!\n";
    }

    if (!isMatrixSymmetric(stiffness_matrix_local, 1e-5)) {
        std::cout << "Stiffness matrix not symmetric " + finite_element_name
                  << "!\n";
    }

    std::vector<double> vector_of_ones(number_of_finite_element_vertices, 1.0);
    std::vector<double> result_of_stiffness_multiplication(
        number_of_finite_element_vertices, 0.0);

    BasisFunctions::multiplyMatrixByVector(stiffness_matrix_local,
                                           vector_of_ones,
                                           result_of_stiffness_multiplication);

    double m = 0.0;
#pragma unroll 4
    for (double x : result_of_stiffness_multiplication) {
        m = std::max(m, std::abs(x));
    }

    if (m > 1e-5) {
        std::cout << "Sum of stiffness matrix rows not zero at " +
                         finite_element_name
                  << "!\n";
    }

    if (finite_element_name.starts_with("Tetrahedron")) {
        std::vector<double> result_of_mass_multiplication(
            number_of_finite_element_vertices, 0.0);

        BasisFunctions::multiplyMatrixByVector(
            mass_matrix_local, vector_of_ones, result_of_mass_multiplication);

        Point v0 = nodes[finite_elements[finite_element_index][0]];
        Point v1 = nodes[finite_elements[finite_element_index][1]];
        Point v2 = nodes[finite_elements[finite_element_index][2]];
        Point v3 = nodes[finite_elements[finite_element_index][3]];

        double v =
            std::abs((((v1.x - v0.x) * ((v2.y - v0.y) * (v3.z - v0.z) -
                                        (v2.z - v0.z) * (v3.y - v0.y))) -
                      ((v1.y - v0.y) * ((v2.x - v0.x) * (v3.z - v0.z) -
                                        (v2.z - v0.z) * (v3.x - v0.x))) +
                      ((v1.z - v0.z) * ((v2.x - v0.x) * (v3.y - v0.y) -
                                        (v2.y - v0.y) * (v3.x - v0.x))))) /
            6.0;
        double expected = gamma * v / 4.0;
#pragma unroll 4
        for (int i = 0; i < number_of_finite_element_vertices; ++i) {
            if (std::abs(result_of_mass_multiplication[i] - expected) > 1e-5) {
                std::cout << "Sum of mass matrix rows incorrect at " +
                                 finite_element_name
                          << "!\n";
            }
        }
    }
}

void FEM::printResultInfoToFile(const char* file_name,
                                const std::vector<Point>& evaluation_points) {
    std::ofstream result_output_file(file_name);

    const auto solution = slae.getResultVector();

    result_output_file << std::fixed << std::setprecision(6);

    result_output_file << "# Nodes\n";
    result_output_file << "# "
                          "----------------------------------------------------"
                          "----------------------\n";
    result_output_file << "# ID" << std::setw(14) << "X" << std::setw(14) << "Y"
                       << std::setw(14) << "Z" << std::setw(14) << "U"
                       << std::setw(14) << "U true\n";
    result_output_file << "# "
                          "----------------------------------------------------"
                          "----------------------\n";

#pragma unroll 4
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        result_output_file << std::setw(4) << i << std::setw(14) << nodes[i].x
                           << std::setw(14) << nodes[i].y << std::setw(14)
                           << nodes[i].z << std::setw(14) << solution[i]
                           << std::setw(14) << calculateU(nodes[i]) << '\n';
    }

    result_output_file << "\n\n# Evaluation points\n";
    result_output_file << "# "
                          "----------------------------------------------------"
                          "----------------------\n";
    result_output_file << "# ID" << std::setw(14) << "X" << std::setw(14) << "Y"
                       << std::setw(14) << "Z" << std::setw(14) << "U"
                       << std::setw(14) << "U true\n";
    ;
    result_output_file << "# "
                          "----------------------------------------------------"
                          "----------------------\n";

    double value = 0.0;
    Point p = evaluation_points[0];
#pragma unroll 4
    for (int j = 0; j < finite_elements[0].size(); j++) {
        value += solution[j] * BasisFunctions::getLinearBasisFunctionForCube(
                                   j, nodes, p, finite_elements[0]);
    }

    result_output_file << std::setw(4) << 0 << std::setw(14) << p.x
                       << std::setw(14) << p.y << std::setw(14) << p.z
                       << std::setw(14) << value << std::setw(14)
                       << calculateU(p) << '\n';

    value = 0.0;
    p = evaluation_points[1];
#pragma unroll 4
    for (int j = 0; j < finite_elements[1].size(); j++) {
        value +=
            solution[j + 8] * BasisFunctions::getLinearBasisFunctionForPyramide(
                              j, nodes, p, finite_elements[1]);
    }

    result_output_file << std::setw(4) << 1 << std::setw(14) << p.x
                       << std::setw(14) << p.y << std::setw(14) << p.z
                       << std::setw(14) << value << std::setw(14)
                       << calculateU(p) << '\n';

#pragma unroll 4
    for (std::size_t i = 2; i < evaluation_points.size(); ++i) {
        const Point& p = evaluation_points[i];
        double value = 0.0;

#pragma unroll 4
        for (int j = 0; j < finite_elements[i].size(); j++) {
            value += solution[j] *
                     BasisFunctions::getLinearBasisFunctionForTetrahedron(
                         j, nodes, p, finite_elements[i]);
        }

        result_output_file << std::setw(4) << i << std::setw(14) << p.x
                           << std::setw(14) << p.y << std::setw(14) << p.z
                           << std::setw(14) << value << std::setw(14)
                           << calculateU(p) << '\n';
    }

    result_output_file.close();
}