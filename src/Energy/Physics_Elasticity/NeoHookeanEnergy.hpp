//
//  NeoHookeanEnergy.hpp
//  IPC
//
//  Created by Minchen Li on 6/19/18.
//

#ifndef NeoHookeanEnergy_hpp
#define NeoHookeanEnergy_hpp

#include "IsotropicEnergy.hpp"

namespace IPC {

template <int dim>
class NeoHookeanEnergy : public IsotropicEnergy<dim> {
    typedef IsotropicEnergy<dim> Base;

public:
    virtual void compute_E(const Eigen::Matrix<double, dim, 1>& singularValues,
        double u, double lambda,
        double& E) const;
    virtual void compute_dE_div_dsigma(const Eigen::Matrix<double, dim, 1>& singularValues,
        double u, double lambda,
        Eigen::Matrix<double, dim, 1>& dE_div_dsigma) const;
    virtual void compute_d2E_div_dsigma2(const Eigen::Matrix<double, dim, 1>& singularValues,
        double u, double lambda,
        Eigen::Matrix<double, dim, dim>& d2E_div_dsigma2) const;
    virtual void compute_BLeftCoef(const Eigen::Matrix<double, dim, 1>& singularValues,
        double u, double lambda,
        Eigen::Matrix<double, dim*(dim - 1) / 2, 1>& BLeftCoef) const;

    virtual void checkEnergyVal(const Mesh<dim>& data) const; // check with isometric case

public:
    NeoHookeanEnergy(void);
};

} // namespace IPC

#endif /* NeoHookeanEnergy_hpp */
