#ifndef FEM_H
#define FEM_H

#include <vector>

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

#endif