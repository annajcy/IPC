//
//  Energy.hpp
//  IPC
//
//  Created by Minchen Li on 8/31/17.
//

#ifndef Energy_hpp
#define Energy_hpp

#include "Mesh.hpp"

#ifdef USE_CLOSEDFORMSVD2D
#include "ClosedFormSVD2d.hpp"
#else
#include "AutoFlipSVD.hpp"
#endif

#include "LinSysSolver.hpp"

#include <iostream>

namespace IPC {

// a class for energy terms in the objective of an optimization problem
template <int dim>
class Energy {
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
protected:
    const bool needElemInvSafeGuard;

public:
    Energy(bool p_needElemInvSafeGuard);
    virtual ~Energy(void);

public:
    bool getNeedElemInvSafeGuard(void) const;

public:
    // interfaces to time integration methods
    virtual void computeEnergyVal(const Mesh<dim>& data, int redoSVD,
        std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
        std::vector<Eigen::Matrix<double, dim, dim>>& F,
        double coef,
        double& energyVal) const;
    virtual void computeGradient(const Mesh<dim>& data, bool redoSVD,
        std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
        std::vector<Eigen::Matrix<double, dim, dim>>& F,
        double coef,
        Eigen::VectorXd& gradient,
        bool projectDBC = true) const;
    virtual void computeHessian(const Mesh<dim>& data, bool redoSVD,
        std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
        std::vector<Eigen::Matrix<double, dim, dim>>& F,
        double coef,
        LinSysSolver<Eigen::VectorXi, Eigen::VectorXd>* linSysSolver,
        bool projectSPD = true,
        bool projectDBC = true) const;

    virtual void checkEnergyVal(const Mesh<dim>& data) const;
    virtual void checkGradient(const Mesh<dim>& data) const; // check with finite difference method, according to energyVal
    virtual void checkHessian(const Mesh<dim>& data, bool triplet = false) const; // check with finite difference method, according to gradient

    virtual void filterStepSize(const Mesh<dim>& data,
        const Eigen::VectorXd& searchDir,
        double& stepSize) const;
};

} // namespace IPC

#endif /* Energy_hpp */
