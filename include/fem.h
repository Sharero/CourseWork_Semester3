#ifndef FEM_H
#define FEM_H

#include <vector>

#include "../include/slae.h"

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

    std::vector<std::vector<double>> mass_matrix_local;
    std::vector<std::vector<double>> stiffness_matrix_local;

    std::vector<double> right_part_local;

    SLAE slae;

    std::size_t nodes_count{0};
    std::size_t finite_elements_count{0};

    double lambda{1.0};
    double gamma{1.0};

    static double calculateU(Point point);

    void generateGrid();
    void generateNodes();
    void generateFiniteElements();
    void generateBoundaryConditions();

    void generatePortrait();
    void calculateLocalComponents(int index_of_finite_element);

    void printNodesInfoToFile(const char* file_name);
    void printFiniteElementsInfoToFile(const char* file_name);
    void printBoundaryConditionsInfoToFile(const char* file_name);
    static void printConnectionsInfoToFile(
        const char* file_name, const std::vector<std::set<int>>& connections);
    void printBasisFunctionsDeltaPropertyToFile(const char* file_name);
};

#endif