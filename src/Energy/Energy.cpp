//
//  Energy.cpp
//  IPC
//
//  Created by Minchen Li on 9/4/17.
//

#include "Energy.hpp"
#include "get_feasible_steps.hpp"
#include "IglUtils.hpp"
#include "Timer.hpp"

#include "LinSysSolver.hpp"

#include <igl/avg_edge_length.h>

#ifdef USE_TBB
#include <tbb/parallel_for.h>
#endif

#include <fstream>
#include <iostream>

extern std::string outputFolderPath;
extern std::ofstream logFile;
extern Timer timer_temp, timer_temp2;

namespace IPC {

template <int dim>
Energy<dim>::Energy(
    bool p_needElemInvSafeGuard)
    : needElemInvSafeGuard(p_needElemInvSafeGuard)
{
}

template <int dim>
Energy<dim>::~Energy(void)
{
}

template <int dim>
bool Energy<dim>::getNeedElemInvSafeGuard(void) const
{
    return needElemInvSafeGuard;
}

template <int dim>
void Energy<dim>::computeEnergyVal(const Mesh<dim>& data, int redoSVD,
    std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
    std::vector<Eigen::Matrix<double, dim, dim>>& F,
    double coef,
    double& energyVal) const
{
    assert(0 && "please implement this method in the subclass!");
}
template <int dim>
void Energy<dim>::computeGradient(const Mesh<dim>& data, bool redoSVD,
    std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
    std::vector<Eigen::Matrix<double, dim, dim>>& F,
    double coef,
    Eigen::VectorXd& gradient,
    bool projectDBC) const
{
    assert(0 && "please implement this method in the subclass!");
}
template <int dim>
void Energy<dim>::computeHessian(const Mesh<dim>& data, bool redoSVD,
    std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
    std::vector<Eigen::Matrix<double, dim, dim>>& F,
    double coef,
    LinSysSolver<Eigen::VectorXi, Eigen::VectorXd>* linSysSolver,
    bool projectSPD,
    bool projectDBC) const
{
    assert(0 && "please implement this method in the subclass!");
}

template <int dim>
void Energy<dim>::checkEnergyVal(const Mesh<dim>& data) const
{
    assert(0 && "please implement this method in the subclass!");
}

template <int dim>
void Energy<dim>::checkGradient(const Mesh<dim>& data) const
{
    std::cout << "checking energy gradient computation..." << std::endl;

    std::vector<Eigen::Matrix<double, dim, dim>> F(data.F.rows());
    std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>> svd(data.F.rows());

    double energyVal0;
    computeEnergyVal(data, true, svd, F, 1.0, energyVal0);
    std::cout << "checkGrad E0 = " << energyVal0 << std::endl;
    const double h = 1.0e-6 * igl::avg_edge_length(data.V, data.F);
    Mesh<dim> perturbed = data;
    Eigen::VectorXd gradient_finiteDiff;
    gradient_finiteDiff.resize(data.V.rows() * dim);
    for (int vI = 0; vI < data.V.rows(); vI++) {
        for (int dimI = 0; dimI < dim; dimI++) {
            perturbed.V = data.V;
            perturbed.V(vI, dimI) += h;
            double energyVal_perturbed;
            computeEnergyVal(perturbed, true, svd, F, 1.0, energyVal_perturbed);
            gradient_finiteDiff[vI * dim + dimI] = (energyVal_perturbed - energyVal0) / h;
        }

        if (((vI + 1) % 100) == 0) {
            std::cout << vI + 1 << "/" << data.V.rows() << " vertices computed" << std::endl;
        }
    }
    for (const auto vI : data.DBCVertexIds) {
        gradient_finiteDiff.segment<dim>(dim * vI).setZero();
    }

    Eigen::VectorXd gradient_symbolic;
    computeGradient(data, true, svd, F, 1.0, gradient_symbolic);

    Eigen::VectorXd difVec = gradient_symbolic - gradient_finiteDiff;
    const double dif_L2 = difVec.norm();
    const double relErr = dif_L2 / gradient_finiteDiff.norm();

    std::cout << "L2 dist = " << dif_L2 << ", relErr = " << relErr << std::endl;

    logFile << "check gradient:" << std::endl;
    logFile << "g_symbolic =\n"
            << gradient_symbolic << std::endl;
    logFile << "g_finiteDiff = \n"
            << gradient_finiteDiff << std::endl;
}

template <int dim>
void Energy<dim>::checkHessian(const Mesh<dim>& data, bool triplet) const
{
    (void)triplet;

    std::cout << "checking energy hessian computation..." << std::endl;

    std::vector<Eigen::Matrix<double, dim, dim>> F(data.F.rows());
    std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>> svd(data.F.rows());

    Eigen::VectorXd gradient0;
    computeGradient(data, true, svd, F, 1.0, gradient0);
    const double h = 1.0e-6 * igl::avg_edge_length(data.V, data.F);
    Mesh<dim> perturbed = data;
    Eigen::SparseMatrix<double> hessian_finiteDiff;
    hessian_finiteDiff.resize(data.V.rows() * dim, data.V.rows() * dim);
    for (int vI = 0; vI < data.V.rows(); vI++) {
        if (data.DBCVertexIds.find(vI) != data.DBCVertexIds.end()) {
            hessian_finiteDiff.insert(vI * dim, vI * dim) = 1.0;
            hessian_finiteDiff.insert(vI * dim + 1, vI * dim + 1) = 1.0;
            if constexpr (dim == 3) {
                hessian_finiteDiff.insert(vI * dim + 2, vI * dim + 2) = 1.0;
            }
            continue;
        }

        for (int dimI = 0; dimI < dim; dimI++) {
            perturbed.V = data.V;
            perturbed.V(vI, dimI) += h;
            Eigen::VectorXd gradient_perturbed;
            computeGradient(perturbed, true, svd, F, 1.0, gradient_perturbed);
            Eigen::VectorXd hessian_colI = (gradient_perturbed - gradient0) / h;
            int colI = vI * dim + dimI;
            for (int rowI = 0; rowI < data.V.rows() * dim; rowI++) {
                if (data.DBCVertexIds.find(rowI / dim) == data.DBCVertexIds.end() && hessian_colI[rowI] != 0.0) {
                    hessian_finiteDiff.insert(rowI, colI) = hessian_colI[rowI];
                }
            }
        }

        if (((vI + 1) % 100) == 0) {
            std::cout << vI + 1 << "/" << data.V.rows() << " vertices computed" << std::endl;
        }
    }

    Eigen::SparseMatrix<double> hessian_symbolicPK;

    LinSysSolver<Eigen::VectorXi, Eigen::VectorXd>* linSysSolver;
    linSysSolver = LinSysSolver<Eigen::VectorXi, Eigen::VectorXd>::create(IPC_DEFAULT_LINSYSSOLVER);
    linSysSolver->set_pattern(data.vNeighbor, data.DBCVertexIds);
    linSysSolver->setZero();
    computeHessian(data, true, svd, F, 1.0, linSysSolver, false);
    linSysSolver->getCoeffMtr(hessian_symbolicPK);

    Eigen::SparseMatrix<double> difMtrPK = hessian_symbolicPK - hessian_finiteDiff;
    const double difPK_L2 = difMtrPK.norm();
    const double relErrPK = difPK_L2 / hessian_finiteDiff.norm();
    std::cout << "PK L2 dist = " << difPK_L2 << ", relErr = " << relErrPK << std::endl;
    IglUtils::writeSparseMatrixToFile(outputFolderPath + "H_symbolicPK", hessian_symbolicPK, true);

    IglUtils::writeSparseMatrixToFile(outputFolderPath + "H_finiteDiff", hessian_finiteDiff, true);
}

template <int dim>
void Energy<dim>::filterStepSize(const Mesh<dim>& data, const Eigen::VectorXd& searchDir, double& stepSize) const
{
    if (needElemInvSafeGuard) {
        Eigen::VectorXd output(data.F.rows());
        if constexpr (dim == 2) {
            computeInjectiveStepSize_2d(data.F, data.V, searchDir, 1.0e-6, 0.1, output.data());
        }
        else {
            computeInjectiveStepSize_3d(data.F, data.V, searchDir, 1.0e-6, 0.2, output.data());
        }

        double tentativeStepSize = output.minCoeff();
        if ((tentativeStepSize > 0.0) && (tentativeStepSize < stepSize)) {
            stepSize = tentativeStepSize;
        }
    }
}

template class Energy<DIM>;

} // namespace IPC
