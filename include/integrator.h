#ifndef INTEGRATOR_H
#define INTEGRATOR_H

#include <vector>

#include "../include/fem.h"

class Integrator {
   public:
    static std::vector<std::vector<double>>
    integrateForLocalStiffnessMatrixForPyramide(
        const std::vector<Point>& nodes, const std::vector<int>& node_indexes);

    static std::vector<std::vector<double>>
    integrateForLocalMassMatrixForPyramide(
        const std::vector<Point>& nodes, const std::vector<int>& node_indexes);
};
#endif
