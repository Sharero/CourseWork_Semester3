#ifndef FEM_H
#define FEM_H

#include <cstdint>
#include <string>
#include <vector>

#include "../include/slae.h"

enum class ELEMENT_TYPE : std::uint8_t { Cube, Pyramide, Tetrahedron };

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
    static double calculateF(Point point);

    static int calculateEta(int i);
    static int calculateNu(int i);
    static int calculateGamma(int i);

    void generateGrid();
    void generateNodes();
    void generateFiniteElements();
    void generateBoundaryConditions();

    void calculateLocalMatrices(ELEMENT_TYPE element_type,
                                int index_of_finite_element);
    void calculateLocalMatricesForCube(int index_of_finite_element);
    void calculateLocalMatricesForPyramide(int index_of_finite_element);
    void calculateLocalMatricesForTetrahedron(int index_of_finite_element);

    void calculateLocalRightPartVector(ELEMENT_TYPE element_type,
                                       int index_of_finite_element);
    void calculateLocalRightPartVectorForCube(int index_of_finite_element);
    void calculateLocalRightPartVectorForPyramide(int index_of_finite_element);
    void calculateLocalRightPartVectorForTetrahedron(
        int index_of_finite_element);

    void generatePortrait();
    void calculateLocalComponents(int index_of_finite_element);

    void assemblyGlobalComponents();

    void solveFEM();

    static void resetLocalMatricesOutputFile(const char* file_name);

    void testLocalMassMatrixForCube(int index_of_finite_element);
    void testLocalStiffnessMatrixForCube(int index_of_finite_element);

    void testLocalMassMatrixForTetrahedron(int index_of_finite_element);
    void testLocalStiffnessMatrixForTetrahedron(int index_of_finite_element);

    void printNodesInfoToFile(const char* file_name);
    void printFiniteElementsInfoToFile(const char* file_name);
    void printBoundaryConditionsInfoToFile(const char* file_name);
    static void printConnectionsInfoToFile(
        const char* file_name, const std::vector<std::set<int>>& connections);
    void printBasisFunctionsDeltaPropertyToFile(const char* file_name);
    void printLocalMatricesInfoToFile(const char* file_name,
                                      const std::string& element_name);
    void printResultInfoToFile(const char* file_name,
                               const std::vector<Point>& evaluation_points);

    static bool isMatrixSymmetric(
        const std::vector<std::vector<double>>& matrix, double tol);
    void testLocalComponents(const std::string& finite_element_name,
                             int finite_element_index) const;
};

#endif