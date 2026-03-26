//
//  IsotropicEnergy.cpp
//  IPC
//

#include "IsotropicEnergy.hpp"
#include "IglUtils.hpp"

#ifdef USE_TBB
#include <tbb/parallel_for.h>
#endif

namespace IPC {

template <int dim>
IsotropicEnergy<dim>::IsotropicEnergy(bool p_needElemInvSafeGuard)
    : Energy<dim>(p_needElemInvSafeGuard)
{
}

template <int dim>
IsotropicEnergy<dim>::~IsotropicEnergy(void)
{
}

template <int dim>
void IsotropicEnergy<dim>::setElasticHessianKernel(const ElasticHessianKernel kernel)
{
    elasticHessianKernel = kernel;
}

template <int dim>
ElasticHessianKernel IsotropicEnergy<dim>::getElasticHessianKernel(void) const
{
    return elasticHessianKernel;
}

template <int dim>
void IsotropicEnergy<dim>::computeEnergyVal(const Mesh<dim>& data, int redoSVD,
    std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
    std::vector<Eigen::Matrix<double, dim, dim>>& F,
    double coef,
    double& energyVal) const
{
    computeEnergyValBySVD(data, redoSVD, svd, F, coef, energyVal);
}

template <int dim>
void IsotropicEnergy<dim>::computeGradient(const Mesh<dim>& data, bool redoSVD,
    std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
    std::vector<Eigen::Matrix<double, dim, dim>>& F,
    double coef,
    Eigen::VectorXd& gradient,
    bool projectDBC) const
{
    computeGradientByPK(data, redoSVD, svd, F, coef, gradient, projectDBC);
}

template <int dim>
void IsotropicEnergy<dim>::computeHessian(const Mesh<dim>& data, bool redoSVD,
    std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
    std::vector<Eigen::Matrix<double, dim, dim>>& F,
    double coef,
    LinSysSolver<Eigen::VectorXi, Eigen::VectorXd>* linSysSolver,
    bool projectSPD,
    bool projectDBC) const
{
    computeHessianByPK(data, redoSVD, svd, F, coef, linSysSolver, projectSPD, projectDBC);
}

template <int dim>
void IsotropicEnergy<dim>::getEnergyValPerElem(const Mesh<dim>& data,
    Eigen::VectorXd& energyValPerElem,
    bool uniformWeight) const
{
    std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>> svd(data.F.rows());
    std::vector<Eigen::Matrix<double, dim, dim>> F(data.F.rows());
    getEnergyValPerElemBySVD(data, true, svd, F, energyValPerElem, uniformWeight);
}

template <int dim>
void IsotropicEnergy<dim>::getEnergyValPerElemBySVD(const Mesh<dim>& data, int redoSVD,
    std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
    std::vector<Eigen::Matrix<double, dim, dim>>& F,
    Eigen::VectorXd& energyValPerElem,
    bool uniformWeight) const
{
    energyValPerElem.resize(data.F.rows());
#ifdef USE_TBB
    tbb::parallel_for(0, (int)data.F.rows(), 1, [&](int triI) {
#else
    for (int triI = 0; triI < data.F.rows(); triI++) {
#endif
        if (redoSVD) {
            const Eigen::Matrix<int, 1, dim + 1>& triVInd = data.F.row(triI);
            Eigen::Matrix<double, dim, dim> Xt;
            Xt.col(0) = (data.V.row(triVInd[1]) - data.V.row(triVInd[0])).transpose();
            Xt.col(1) = (data.V.row(triVInd[2]) - data.V.row(triVInd[0])).transpose();
            if constexpr (dim == 3) {
                Xt.col(2) = (data.V.row(triVInd[3]) - data.V.row(triVInd[0])).transpose();
            }
            F[triI] = Xt * data.restTriInv[triI];

            svd[triI].compute(F[triI], Eigen::ComputeFullU | Eigen::ComputeFullV);
        }

        compute_E(svd[triI].singularValues(), data.u[triI], data.lambda[triI], energyValPerElem[triI]);
        if (!uniformWeight) {
            energyValPerElem[triI] *= data.triArea[triI];
        }
    }
#ifdef USE_TBB
    );
#endif
}

template <int dim>
void IsotropicEnergy<dim>::computeEnergyValBySVD(const Mesh<dim>& data, int redoSVD,
    std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
    std::vector<Eigen::Matrix<double, dim, dim>>& F,
    double coef,
    double& energyVal) const
{
    Eigen::VectorXd energyValPerElem;
    getEnergyValPerElemBySVD(data, redoSVD, svd, F, energyValPerElem);
    energyVal = coef * energyValPerElem.sum();
}

template <int dim>
void IsotropicEnergy<dim>::computeGradientByPK(const Mesh<dim>& data, bool redoSVD,
    std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
    std::vector<Eigen::Matrix<double, dim, dim>>& F,
    double coef,
    Eigen::VectorXd& gradient,
    bool projectDBC) const
{
    std::vector<Eigen::Matrix<double, dim*(dim + 1), 1>> gradient_cont(data.F.rows());
#ifdef USE_TBB
    tbb::parallel_for(0, (int)data.F.rows(), 1, [&](int triI)
#else
    for (int triI = 0; triI < data.F.rows(); triI++)
#endif
        {
            computeGradientByPK(data, triI, redoSVD,
                svd[triI], F[triI], coef,
                gradient_cont[triI]);
        }
#ifdef USE_TBB
    );
#endif

    gradient.conservativeResize(data.V.rows() * dim);
    gradient.setZero();
#ifdef USE_TBB
    tbb::parallel_for(0, (int)data.V.rows(), 1, [&](int vI)
#else
    for (int vI = 0; vI < data.V.rows(); vI++)
#endif
        {
            int _dimVI = vI * dim;
            for (const auto FLocI : data.vFLoc[vI]) {
                gradient.segment<dim>(_dimVI) += gradient_cont[FLocI.first].segment(FLocI.second * dim, dim);
            }
        }
#ifdef USE_TBB
    );
#endif

    if (projectDBC) {
        for (const auto vI : data.DBCVertexIds) {
            gradient.segment<dim>(dim * vI).setZero();
        }
    }
}

template <int dim>
void IsotropicEnergy<dim>::computeHessianByPK(const Mesh<dim>& data, bool redoSVD,
    std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
    std::vector<Eigen::Matrix<double, dim, dim>>& F,
    double coef,
    LinSysSolver<Eigen::VectorXi, Eigen::VectorXd>* linSysSolver,
    bool projectSPD,
    bool projectDBC) const
{
    std::vector<Eigen::Matrix<double, dim*(dim + 1), dim*(dim + 1)>> triHessians(data.F.rows());
    std::vector<Eigen::Matrix<int, 1, dim + 1>> vInds(data.F.rows());
#ifdef USE_TBB
    tbb::parallel_for(0, (int)data.F.rows(), 1, [&](int triI)
#else
    for (int triI = 0; triI < data.F.rows(); triI++)
#endif
        {
            computeHessianByPK(data, triI, redoSVD,
                svd[triI], F[triI], coef,
                triHessians[triI], vInds[triI],
                projectSPD, projectDBC);
        }
#ifdef USE_TBB
    );
#endif
#ifdef USE_TBB
    tbb::parallel_for(0, (int)data.V.rows(), 1, [&](int vI)
#else
    for (int vI = 0; vI < data.V.rows(); vI++)
#endif
        {
            for (const auto FLocI : data.vFLoc[vI]) {
                IglUtils::addBlockToMatrix<dim>(triHessians[FLocI.first].block(FLocI.second * dim, 0,
                                                    dim, dim * (dim + 1)),
                    vInds[FLocI.first], FLocI.second, linSysSolver);
            }
        }
#ifdef USE_TBB
    );
#endif
}

template <int dim>
void IsotropicEnergy<dim>::computeGradientByPK(const Mesh<dim>& data,
    int elemI, bool redoSVD,
    AutoFlipSVD<Eigen::Matrix<double, dim, dim>>& svd,
    Eigen::Matrix<double, dim, dim>& F,
    double coef,
    Eigen::Matrix<double, dim*(dim + 1), 1>& gradient) const
{
    const Eigen::Matrix<double, dim, dim>& A = data.restTriInv[elemI];

    if (redoSVD) {
        const Eigen::Matrix<int, 1, dim + 1>& triVInd = data.F.row(elemI);

        Eigen::Matrix<double, dim, dim> Xt;
        Xt.col(0) = (data.V.row(triVInd[1]) - data.V.row(triVInd[0])).transpose();
        Xt.col(1) = (data.V.row(triVInd[2]) - data.V.row(triVInd[0])).transpose();
        if constexpr (dim == 3) {
            Xt.col(2) = (data.V.row(triVInd[3]) - data.V.row(triVInd[0])).transpose();
        }

        F = Xt * A;

        svd.compute(F, Eigen::ComputeFullU | Eigen::ComputeFullV);
    }

    Eigen::Matrix<double, dim, dim> P;
    compute_dE_div_dF(F, svd,
        data.u[elemI], data.lambda[elemI], P);

    const double w = coef * data.triArea[elemI];
    P *= w;

    IglUtils::assembleElasticityGradientLegacy<dim>(P, A, gradient);
}

template <int dim>
void IsotropicEnergy<dim>::computeHessianByPK(const Mesh<dim>& data,
    int elemI, bool redoSVD,
    AutoFlipSVD<Eigen::Matrix<double, dim, dim>>& svd,
    Eigen::Matrix<double, dim, dim>& F,
    double coef,
    Eigen::Matrix<double, dim*(dim + 1), dim*(dim + 1)>& hessian,
    Eigen::Matrix<int, 1, dim + 1>& vInd,
    bool projectSPD,
    bool projectDBC) const
{
    const Eigen::Matrix<int, 1, dim + 1>& triVInd = data.F.row(elemI);

    const Eigen::Matrix<double, dim, dim>& A = data.restTriInv[elemI];

    if (redoSVD) {
        Eigen::Matrix<double, dim, dim> Xt;
        Xt.col(0) = (data.V.row(triVInd[1]) - data.V.row(triVInd[0])).transpose();
        Xt.col(1) = (data.V.row(triVInd[2]) - data.V.row(triVInd[0])).transpose();
        if constexpr (dim == 3) {
            Xt.col(2) = (data.V.row(triVInd[3]) - data.V.row(triVInd[0])).transpose();
        }
        F = Xt * A;
        svd.compute(F, Eigen::ComputeFullU | Eigen::ComputeFullV);
    }

    Eigen::Matrix<double, dim * dim, dim * dim> wdP_div_dF;
    const double w = coef * data.triArea[elemI];
    compute_dP_div_dF(svd, data.u[elemI], data.lambda[elemI],
        wdP_div_dF, w, projectSPD);
    if constexpr (dim == 3) {
        switch (elasticHessianKernel) {
        case ElasticHessianKernel::Legacy:
            IglUtils::assembleElasticityHessianLegacy<dim>(wdP_div_dF, A, hessian);
            break;

        case ElasticHessianKernel::GOperator: {
            Eigen::Matrix<double, dim + 1, dim> G;
            IglUtils::computeDeformationGradientOperator<dim>(A, G);
            IglUtils::assembleElasticityHessianGOperator<dim>(wdP_div_dF, G, hessian);
            break;
        }

        case ElasticHessianKernel::Kronecker: {
            Eigen::Matrix<double, dim + 1, dim> G;
            IglUtils::computeDeformationGradientOperator<dim>(A, G);
            IglUtils::assembleElasticityHessianKronecker<dim>(wdP_div_dF, G, hessian);
            break;
        }
        }
    }
    else {
        IglUtils::assembleElasticityHessianLegacy<dim>(wdP_div_dF, A, hessian);
    }

    vInd[0] = data.isProjectDBCVertex(triVInd[0], projectDBC) ? (-triVInd[0] - 1) : triVInd[0];
    vInd[1] = data.isProjectDBCVertex(triVInd[1], projectDBC) ? (-triVInd[1] - 1) : triVInd[1];
    vInd[2] = data.isProjectDBCVertex(triVInd[2], projectDBC) ? (-triVInd[2] - 1) : triVInd[2];
    if constexpr (dim == 3) {
        vInd[3] = data.isProjectDBCVertex(triVInd[3], projectDBC) ? (-triVInd[3] - 1) : triVInd[3];
    }
}

template <int dim>
void IsotropicEnergy<dim>::compute_E(const Eigen::Matrix<double, dim, 1>& singularValues,
    double u, double lambda,
    double& E) const
{
    assert(0 && "please implement this method in the subclass!");
}

template <int dim>
void IsotropicEnergy<dim>::compute_dE_div_dsigma(const Eigen::Matrix<double, dim, 1>& singularValues,
    double u, double lambda,
    Eigen::Matrix<double, dim, 1>& dE_div_dsigma) const
{
    assert(0 && "please implement this method in the subclass!");
}

template <int dim>
void IsotropicEnergy<dim>::compute_d2E_div_dsigma2(const Eigen::Matrix<double, dim, 1>& singularValues,
    double u, double lambda,
    Eigen::Matrix<double, dim, dim>& d2E_div_dsigma2) const
{
    assert(0 && "please implement this method in the subclass!");
}

template <int dim>
void IsotropicEnergy<dim>::compute_BLeftCoef(const Eigen::Matrix<double, dim, 1>& singularValues,
    double u, double lambda,
    Eigen::Matrix<double, dim*(dim - 1) / 2, 1>& BLeftCoef) const
{
    assert(0 && "please implement this method in the subclass!");
}

template <int dim>
void IsotropicEnergy<dim>::compute_dE_div_dF(const Eigen::Matrix<double, dim, dim>& F,
    const AutoFlipSVD<Eigen::Matrix<double, dim, dim>>& svd,
    double u, double lambda,
    Eigen::Matrix<double, dim, dim>& dE_div_dF) const
{
    (void)F;

    Eigen::Matrix<double, dim, 1> dE_div_dsigma;
    compute_dE_div_dsigma(svd.singularValues(), u, lambda, dE_div_dsigma);
    dE_div_dF = svd.matrixU() * dE_div_dsigma.asDiagonal() * svd.matrixV().transpose();
}

template <int dim>
void IsotropicEnergy<dim>::compute_dP_div_dF(const AutoFlipSVD<Eigen::Matrix<double, dim, dim>>& svd,
    double u, double lambda,
    Eigen::Matrix<double, dim * dim, dim * dim>& dP_div_dF,
    double w, bool projectSPD) const
{
    const Eigen::Matrix<double, dim, 1>& sigma = svd.singularValues();
    Eigen::Matrix<double, dim, 1> dE_div_dsigma;
    compute_dE_div_dsigma(sigma, u, lambda, dE_div_dsigma);
    Eigen::Matrix<double, dim, dim> d2E_div_dsigma2;
    compute_d2E_div_dsigma2(sigma, u, lambda, d2E_div_dsigma2);
    if (projectSPD) {
#if (DIM == 2)
        IglUtils::makePD2d(d2E_div_dsigma2);
#else
        IglUtils::makePD(d2E_div_dsigma2);
#endif
    }

    const int Cdim2 = dim * (dim - 1) / 2;
    Eigen::Matrix<double, Cdim2, 1> BLeftCoef;
    compute_BLeftCoef(sigma, u, lambda, BLeftCoef);
    Eigen::Matrix2d B[Cdim2];
    for (int cI = 0; cI < Cdim2; cI++) {
        int cI_post = (cI + 1) % dim;

        double rightCoef = dE_div_dsigma[cI] + dE_div_dsigma[cI_post];
        double sum_sigma = sigma[cI] + sigma[cI_post];
        const double eps = 1.0e-6;
        if (sum_sigma < eps) {
            rightCoef /= 2.0 * eps;
        }
        else {
            rightCoef /= 2.0 * sum_sigma;
        }

        const double& leftCoef = BLeftCoef[cI];
        B[cI](0, 0) = B[cI](1, 1) = leftCoef + rightCoef;
        B[cI](0, 1) = B[cI](1, 0) = leftCoef - rightCoef;
        if (projectSPD) {
            IglUtils::makePD2d(B[cI]);
        }
    }

    Eigen::Matrix<double, dim * dim, dim * dim> M;
    M.setZero();
    if constexpr (dim == 2) {
        M(0, 0) = w * d2E_div_dsigma2(0, 0);
        M(0, 3) = w * d2E_div_dsigma2(0, 1);
        M.block(1, 1, 2, 2) = w * B[0];
        M(3, 0) = w * d2E_div_dsigma2(1, 0);
        M(3, 3) = w * d2E_div_dsigma2(1, 1);
    }
    else {
        M(0, 0) = w * d2E_div_dsigma2(0, 0);
        M(0, 4) = w * d2E_div_dsigma2(0, 1);
        M(0, 8) = w * d2E_div_dsigma2(0, 2);
        M(4, 0) = w * d2E_div_dsigma2(1, 0);
        M(4, 4) = w * d2E_div_dsigma2(1, 1);
        M(4, 8) = w * d2E_div_dsigma2(1, 2);
        M(8, 0) = w * d2E_div_dsigma2(2, 0);
        M(8, 4) = w * d2E_div_dsigma2(2, 1);
        M(8, 8) = w * d2E_div_dsigma2(2, 2);

        M(1, 1) = w * B[0](0, 0);
        M(1, 3) = w * B[0](0, 1);
        M(3, 1) = w * B[0](1, 0);
        M(3, 3) = w * B[0](1, 1);

        M(5, 5) = w * B[1](0, 0);
        M(5, 7) = w * B[1](0, 1);
        M(7, 5) = w * B[1](1, 0);
        M(7, 7) = w * B[1](1, 1);

        M(2, 2) = w * B[2](1, 1);
        M(2, 6) = w * B[2](1, 0);
        M(6, 2) = w * B[2](0, 1);
        M(6, 6) = w * B[2](0, 0);
    }

    Eigen::Matrix<double, dim * dim, dim * dim>& wdP_div_dF = dP_div_dF;
    const Eigen::Matrix<double, dim, dim>& U = svd.matrixU();
    const Eigen::Matrix<double, dim, dim>& V = svd.matrixV();
    for (int i = 0; i < dim; i++) {
        int _dim_i = i * dim;
        for (int j = 0; j < dim; j++) {
            int ij = _dim_i + j;
            for (int r = 0; r < dim; r++) {
                int _dim_r = r * dim;
                for (int s = 0; s < dim; s++) {
                    int rs = _dim_r + s;
                    if (ij > rs) {
                        continue;
                    }

                    if constexpr (dim == 2) {
                        wdP_div_dF(ij, rs) = M(0, 0) * U(i, 0) * V(j, 0) * U(r, 0) * V(s, 0) + M(0, 3) * U(i, 0) * V(j, 0) * U(r, 1) * V(s, 1) + M(1, 1) * U(i, 0) * V(j, 1) * U(r, 0) * V(s, 1) + M(1, 2) * U(i, 0) * V(j, 1) * U(r, 1) * V(s, 0) + M(2, 1) * U(i, 1) * V(j, 0) * U(r, 0) * V(s, 1) + M(2, 2) * U(i, 1) * V(j, 0) * U(r, 1) * V(s, 0) + M(3, 0) * U(i, 1) * V(j, 1) * U(r, 0) * V(s, 0) + M(3, 3) * U(i, 1) * V(j, 1) * U(r, 1) * V(s, 1);
                    }
                    else {
                        wdP_div_dF(ij, rs) = M(0, 0) * U(i, 0) * V(j, 0) * U(r, 0) * V(s, 0) + M(0, 4) * U(i, 0) * V(j, 0) * U(r, 1) * V(s, 1) + M(0, 8) * U(i, 0) * V(j, 0) * U(r, 2) * V(s, 2) + M(4, 0) * U(i, 1) * V(j, 1) * U(r, 0) * V(s, 0) + M(4, 4) * U(i, 1) * V(j, 1) * U(r, 1) * V(s, 1) + M(4, 8) * U(i, 1) * V(j, 1) * U(r, 2) * V(s, 2) + M(8, 0) * U(i, 2) * V(j, 2) * U(r, 0) * V(s, 0) + M(8, 4) * U(i, 2) * V(j, 2) * U(r, 1) * V(s, 1) + M(8, 8) * U(i, 2) * V(j, 2) * U(r, 2) * V(s, 2) + M(1, 1) * U(i, 0) * V(j, 1) * U(r, 0) * V(s, 1) + M(1, 3) * U(i, 0) * V(j, 1) * U(r, 1) * V(s, 0) + M(3, 1) * U(i, 1) * V(j, 0) * U(r, 0) * V(s, 1) + M(3, 3) * U(i, 1) * V(j, 0) * U(r, 1) * V(s, 0) + M(5, 5) * U(i, 1) * V(j, 2) * U(r, 1) * V(s, 2) + M(5, 7) * U(i, 1) * V(j, 2) * U(r, 2) * V(s, 1) + M(7, 5) * U(i, 2) * V(j, 1) * U(r, 1) * V(s, 2) + M(7, 7) * U(i, 2) * V(j, 1) * U(r, 2) * V(s, 1) + M(2, 2) * U(i, 0) * V(j, 2) * U(r, 0) * V(s, 2) + M(2, 6) * U(i, 0) * V(j, 2) * U(r, 2) * V(s, 0) + M(6, 2) * U(i, 2) * V(j, 0) * U(r, 0) * V(s, 2) + M(6, 6) * U(i, 2) * V(j, 0) * U(r, 2) * V(s, 0);
                    }

                    if (ij < rs) {
                        wdP_div_dF(rs, ij) = wdP_div_dF(ij, rs);
                    }
                }
            }
        }
    }
}

template <int dim>
void IsotropicEnergy<dim>::unitTest_dE_div_dsigma(std::ostream& os) const
{
    std::vector<Eigen::Matrix<double, dim, 1>> testSigma;

    testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Ones());
    if (this->needElemInvSafeGuard) {
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
    }
    else {
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Zero());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
    }

    double YM = 100, PR = 0.4;
    double u = YM / 2.0 / (1.0 + PR);
    double lambda = YM * PR / (1.0 + PR) / (1.0 - 2.0 * PR);

    const double h = 1.0e-6;
    int testI = 0;
    for (const auto& testSigmaI : testSigma) {
        os << "--- unitTest_dE_div_dsigma " << testI << " ---\n"
           << "sigma =\n"
           << testSigmaI << std::endl;

        double E0;
        compute_E(testSigmaI, u, lambda, E0);

        Eigen::Matrix<double, dim, 1> dE_div_dsigma_FD;
        for (int dimI = 0; dimI < dim; dimI++) {
            Eigen::Matrix<double, dim, 1> sigma_perterb = testSigmaI;
            sigma_perterb[dimI] += h;
            double E;
            compute_E(sigma_perterb, u, lambda, E);
            dE_div_dsigma_FD[dimI] = (E - E0) / h;
        }
        os << "dE_div_dsigma_FD =\n"
           << dE_div_dsigma_FD << std::endl;

        Eigen::Matrix<double, dim, 1> dE_div_dsigma_S;
        compute_dE_div_dsigma(testSigmaI, u, lambda, dE_div_dsigma_S);
        os << "dE_div_dsigma_S =\n"
           << dE_div_dsigma_S << std::endl;

        double err = (dE_div_dsigma_FD - dE_div_dsigma_S).norm();
        os << "err = " << err << " (" << err / dE_div_dsigma_FD.norm() * 100 << "%)" << std::endl;

        ++testI;
    }
}

template <int dim>
void IsotropicEnergy<dim>::unitTest_d2E_div_dsigma2(std::ostream& os) const
{
    std::vector<Eigen::Matrix<double, dim, 1>> testSigma;

    testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Ones());
    if (this->needElemInvSafeGuard) {
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
    }
    else {
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Zero());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
    }

    double YM = 100, PR = 0.4;
    double u = YM / 2.0 / (1.0 + PR);
    double lambda = YM * PR / (1.0 + PR) / (1.0 - 2.0 * PR);

    const double h = 1.0e-6;
    int testI = 0;
    for (const auto& testSigmaI : testSigma) {
        os << "--- unitTest_d2E_div_dsigma2 " << testI << " ---\n"
           << "sigma =\n"
           << testSigmaI << std::endl;

        Eigen::Matrix<double, dim, 1> dE_div_dsigma0;
        compute_dE_div_dsigma(testSigmaI, u, lambda, dE_div_dsigma0);

        Eigen::Matrix<double, dim, dim> d2E_div_dsigma2_FD;
        for (int dimI = 0; dimI < dim; dimI++) {
            Eigen::Matrix<double, dim, 1> sigma_perterb = testSigmaI;
            sigma_perterb[dimI] += h;
            Eigen::Matrix<double, dim, 1> dE_div_dsigma;
            compute_dE_div_dsigma(sigma_perterb, u, lambda, dE_div_dsigma);
            d2E_div_dsigma2_FD.row(dimI) = ((dE_div_dsigma - dE_div_dsigma0) / h).transpose();
        }
        os << "d2E_div_dsigma2_FD =\n"
           << d2E_div_dsigma2_FD << std::endl;

        Eigen::Matrix<double, dim, dim> d2E_div_dsigma2_S;
        compute_d2E_div_dsigma2(testSigmaI, u, lambda, d2E_div_dsigma2_S);
        os << "d2E_div_dsigma2_S =\n"
           << d2E_div_dsigma2_S << std::endl;

        double err = (d2E_div_dsigma2_FD - d2E_div_dsigma2_S).norm();
        os << "err = " << err << " (" << err / d2E_div_dsigma2_FD.norm() * 100 << "%)" << std::endl;

        ++testI;
    }
}

template <int dim>
void IsotropicEnergy<dim>::unitTest_BLeftCoef(std::ostream& os) const
{
    std::vector<Eigen::Matrix<double, dim, 1>> testSigma;

    if (this->needElemInvSafeGuard) {
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() + Eigen::Matrix<double, dim, 1>::Ones());
    }
    else {
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Zero());
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
        testSigma.emplace_back(Eigen::Matrix<double, dim, 1>::Random() * 2);
    }

    double YM = 100, PR = 0.4;
    double u = YM / 2.0 / (1.0 + PR);
    double lambda = YM * PR / (1.0 + PR) / (1.0 - 2.0 * PR);

    int testI = 0;
    for (const auto& testSigmaI : testSigma) {
        os << "--- unitTest_BLeftCoef " << testI << " ---\n"
           << "sigma =\n"
           << testSigmaI << std::endl;

        Eigen::Matrix<double, dim*(dim - 1) / 2, 1> BLeftCoef_div;
        Eigen::Matrix<double, dim, 1> dE_div_dsigma;
        compute_dE_div_dsigma(testSigmaI, u, lambda, dE_div_dsigma);
        if constexpr (dim == 2) {
            BLeftCoef_div[0] = (dE_div_dsigma[0] - dE_div_dsigma[1]) / (testSigmaI[0] - testSigmaI[1]) / 2.0;
        }
        else {
            BLeftCoef_div[0] = (dE_div_dsigma[0] - dE_div_dsigma[1]) / (testSigmaI[0] - testSigmaI[1]) / 2.0;
            BLeftCoef_div[1] = (dE_div_dsigma[1] - dE_div_dsigma[2]) / (testSigmaI[1] - testSigmaI[2]) / 2.0;
            BLeftCoef_div[2] = (dE_div_dsigma[2] - dE_div_dsigma[0]) / (testSigmaI[2] - testSigmaI[0]) / 2.0;
        }
        os << "BLeftCoef_div =\n"
           << BLeftCoef_div << std::endl;

        Eigen::Matrix<double, dim*(dim - 1) / 2, 1> BLeftCoef_S;
        compute_BLeftCoef(testSigmaI, u, lambda, BLeftCoef_S);
        os << "BLeftCoef_S =\n"
           << BLeftCoef_S << std::endl;

        double err = (BLeftCoef_div - BLeftCoef_S).norm();
        os << "err = " << err << " (" << err / BLeftCoef_div.norm() * 100 << "%)" << std::endl;

        ++testI;
    }
}

template <int dim>
void IsotropicEnergy<dim>::unitTest_dE_div_dF(std::ostream& os) const
{
    const double h = 1.0e-6;
    std::vector<Eigen::Matrix<double, dim, dim>> testF;

    testF.emplace_back(Eigen::Matrix<double, dim, dim>::Identity());
    if (this->needElemInvSafeGuard) {
        for (int testI = 0; testI < 6; testI++) {
            testF.emplace_back(Eigen::Matrix<double, dim, dim>::Random());
            IglUtils::flipDet_SVD(testF.back());
            testF.back() += 1.0e-2 * Eigen::Matrix<double, dim, dim>::Identity();
        }
    }
    else {
        testF.emplace_back(Eigen::Matrix<double, dim, dim>::Zero());
        for (int testI = 0; testI < 6; testI++) {
            testF.emplace_back(Eigen::Matrix<double, dim, dim>::Random());
        }
    }

    double YM = 100, PR = 0.4;
    double u = YM / 2.0 / (1.0 + PR);
    double lambda = YM * PR / (1.0 + PR) / (1.0 - 2.0 * PR);

    int testI = 0;
    for (const auto& testFI : testF) {
        os << "--- unitTest_dE_div_dF " << testI << " ---\n"
           << "F =\n"
           << testFI << std::endl;

        AutoFlipSVD<Eigen::Matrix<double, dim, dim>> svd0(testFI, Eigen::ComputeFullU | Eigen::ComputeFullV);
        double E0;
        compute_E(svd0.singularValues(), u, lambda, E0);

        Eigen::Matrix<double, dim, dim> P_FD;
        for (int dimI = 0; dimI < dim; dimI++) {
            for (int dimJ = 0; dimJ < dim; dimJ++) {
                Eigen::Matrix<double, dim, dim> F_perterb = testFI;
                F_perterb(dimI, dimJ) += h;

                AutoFlipSVD<Eigen::Matrix<double, dim, dim>> svd(F_perterb, Eigen::ComputeFullU | Eigen::ComputeFullV);
                double E;
                compute_E(svd.singularValues(), u, lambda, E);

                P_FD(dimI, dimJ) = (E - E0) / h;
            }
        }
        os << "P_FD =\n"
           << P_FD << std::endl;

        Eigen::Matrix<double, dim, dim> P_S;
        compute_dE_div_dF(testFI, svd0, u, lambda, P_S);
        os << "P_S =\n"
           << P_S << std::endl;

        double err = (P_FD - P_S).norm();
        os << "err = " << err << " (" << err / P_FD.norm() * 100 << "%)" << std::endl;

        ++testI;
    }
}

template <int dim>
void IsotropicEnergy<dim>::unitTest_dP_div_dF(std::ostream& os) const
{
    const double h = 1.0e-6;
    std::vector<Eigen::Matrix<double, dim, dim>> testF;

    testF.emplace_back(Eigen::Matrix<double, dim, dim>::Identity());
    if (this->needElemInvSafeGuard) {
        for (int testI = 0; testI < 6; testI++) {
            testF.emplace_back(Eigen::Matrix<double, dim, dim>::Random());
            IglUtils::flipDet_SVD(testF.back());
            testF.back() += 1.0e-2 * Eigen::Matrix<double, dim, dim>::Identity();
        }
    }
    else {
        testF.emplace_back(Eigen::Matrix<double, dim, dim>::Zero());
        for (int testI = 0; testI < 6; testI++) {
            testF.emplace_back(Eigen::Matrix<double, dim, dim>::Random());
        }
    }

    double YM = 100, PR = 0.4;
    double u = YM / 2.0 / (1.0 + PR);
    double lambda = YM * PR / (1.0 + PR) / (1.0 - 2.0 * PR);

    int testI = 0;
    for (const auto& testFI : testF) {
        os << "--- unitTest_dP_div_dF " << testI << " ---\n"
           << "F =\n"
           << testFI << std::endl;

        AutoFlipSVD<Eigen::Matrix<double, dim, dim>> svd(testFI, Eigen::ComputeFullU | Eigen::ComputeFullV);
        Eigen::Matrix<double, dim, dim> P0;
        compute_dE_div_dF(testFI, svd, u, lambda, P0);

        Eigen::Matrix<double, dim * dim, dim * dim> dP_div_dF_FD;
        for (int dimI = 0; dimI < dim; dimI++) {
            for (int dimJ = 0; dimJ < dim; dimJ++) {
                Eigen::Matrix<double, dim, dim> F_perterb = testFI;
                F_perterb(dimI, dimJ) += h;
                Eigen::Matrix<double, dim, dim> P;
                AutoFlipSVD<Eigen::Matrix<double, dim, dim>> svd(F_perterb, Eigen::ComputeFullU | Eigen::ComputeFullV);
                compute_dE_div_dF(F_perterb, svd, u, lambda, P);

                Eigen::Matrix<double, dim, dim> FD = (P - P0) / h;
                dP_div_dF_FD.block(0, dimI * dim + dimJ, dim, 1) = FD.row(0).transpose();
                dP_div_dF_FD.block(dim, dimI * dim + dimJ, dim, 1) = FD.row(1).transpose();
                if constexpr (dim == 3) {
                    dP_div_dF_FD.block(dim * 2, dimI * dim + dimJ, dim, 1) = FD.row(2).transpose();
                }
            }
        }
        os << "dP_div_dF_FD =\n"
           << dP_div_dF_FD << std::endl;

        Eigen::Matrix<double, dim * dim, dim * dim> dP_div_dF_S;
        svd.compute(testFI, Eigen::ComputeFullU | Eigen::ComputeFullV);
        compute_dP_div_dF(svd, u, lambda, dP_div_dF_S, 1.0, false);
        os << "dP_div_dF_S =\n"
           << dP_div_dF_S << std::endl;

        double err = (dP_div_dF_FD - dP_div_dF_S).norm();
        os << "err = " << err << " (" << err / dP_div_dF_FD.norm() * 100 << "%)" << std::endl;

        ++testI;
    }
}

template class IsotropicEnergy<DIM>;

} // namespace IPC
