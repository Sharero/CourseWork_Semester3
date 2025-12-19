#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

constexpr int ID_WIDTH = 6;
constexpr int VALUE_WIDTH = 12;
constexpr int LINE_WIDTH = ID_WIDTH + (3 * VALUE_WIDTH);

constexpr auto NODES_OUTPUT_FILE_NAME = std::to_array("./output/nodes.txt");

constexpr auto FINITE_ELEMENTS_OUTPUT_FILE_NAME =
    std::to_array("./output/finite_elements.txt");

constexpr auto FIRST_BOUNDARY_CONDITIONS_OUTPUT_FILE_NAME =
    std::to_array("./output/first_boundary_conditions.txt");

struct Point {
    double x;
    double y;
    double z;
};

class FEM {
   public:
    std::vector<double> grid_x;
    std::vector<double> grid_y;
    std::vector<double> grid_z;

    std::vector<Point> nodes;

    std::vector<std::vector<int>> finite_elements;

    std::vector<std::pair<int, double>> first_boundary_condition_nodes;

    static double calculateU(Point point);

    void generateGrid();
    void generateNodes();
    void generateFiniteElements();
    void generateBoundaryConditions();

    void printNodesInfoToFile(const char* file_name);
    void printFiniteElementsInfoToFile(const char* file_name);
    void printBoundaryConditionsInfoToFile(const char* file_name);
};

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
}