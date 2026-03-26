#ifndef IsotropicEnergy_hpp
#define IsotropicEnergy_hpp

#include "Energy.hpp"

namespace IPC {

enum class ElasticHessianKernel {
    Legacy = 0,
    GOperator = 1,
    Kronecker = 2
};

inline const char* elasticHessianKernelName(const ElasticHessianKernel kernel)
{
    switch (kernel) {
    case ElasticHessianKernel::Legacy:
        return "legacy";
    case ElasticHessianKernel::GOperator:
        return "gop";
    case ElasticHessianKernel::Kronecker:
        return "kron";
    default:
        return "unknown";
    }
}

template <int dim>
class IsotropicEnergy : public Energy<dim> {
public:
    typedef Energy<dim> Base;

protected:
    ElasticHessianKernel elasticHessianKernel = ElasticHessianKernel::Legacy;

public:
    IsotropicEnergy(bool p_needElemInvSafeGuard);
    virtual ~IsotropicEnergy(void);

public:
    void setElasticHessianKernel(ElasticHessianKernel kernel);
    ElasticHessianKernel getElasticHessianKernel(void) const;

public:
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

    virtual void getEnergyValPerElem(const Mesh<dim>& data,
        Eigen::VectorXd& energyValPerElem,
        bool uniformWeight = false) const;

public:
    virtual void getEnergyValPerElemBySVD(const Mesh<dim>& data, int redoSVD,
        std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
        std::vector<Eigen::Matrix<double, dim, dim>>& F,
        Eigen::VectorXd& energyValPerElem,
        bool uniformWeight = false) const;
    virtual void computeEnergyValBySVD(const Mesh<dim>& data, int redoSVD,
        std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
        std::vector<Eigen::Matrix<double, dim, dim>>& F,
        double coef,
        double& energyVal) const;
    virtual void computeGradientByPK(const Mesh<dim>& data, bool redoSVD,
        std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
        std::vector<Eigen::Matrix<double, dim, dim>>& F,
        double coef,
        Eigen::VectorXd& gradient,
        bool projectDBC = true) const;
    virtual void computeHessianByPK(const Mesh<dim>& data, bool redoSVD,
        std::vector<AutoFlipSVD<Eigen::Matrix<double, dim, dim>>>& svd,
        std::vector<Eigen::Matrix<double, dim, dim>>& F,
        double coef,
        LinSysSolver<Eigen::VectorXi, Eigen::VectorXd>* linSysSolver,
        bool projectSPD = true,
        bool projectDBC = true) const;

    virtual void computeGradientByPK(const Mesh<dim>& data,
        int elemI, bool redoSVD,
        AutoFlipSVD<Eigen::Matrix<double, dim, dim>>& svd,
        Eigen::Matrix<double, dim, dim>& F,
        double coef,
        Eigen::Matrix<double, dim*(dim + 1), 1>& gradient) const;
    virtual void computeHessianByPK(const Mesh<dim>& data,
        int elemI, bool redoSVD,
        AutoFlipSVD<Eigen::Matrix<double, dim, dim>>& svd,
        Eigen::Matrix<double, dim, dim>& F,
        double coef,
        Eigen::Matrix<double, dim*(dim + 1), dim*(dim + 1)>& hessian,
        Eigen::Matrix<int, 1, dim + 1>& vInd,
        bool projectSPD = true,
        bool projectDBC = true) const;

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
    virtual void compute_dE_div_dF(const Eigen::Matrix<double, dim, dim>& F,
        const AutoFlipSVD<Eigen::Matrix<double, dim, dim>>& svd,
        double u, double lambda,
        Eigen::Matrix<double, dim, dim>& dE_div_dF) const;
    virtual void compute_dP_div_dF(const AutoFlipSVD<Eigen::Matrix<double, dim, dim>>& svd,
        double u, double lambda,
        Eigen::Matrix<double, dim * dim, dim * dim>& dP_div_dF,
        double w, bool projectSPD = true) const;

public:
    virtual void unitTest_dE_div_dsigma(std::ostream& os = std::cout) const;
    virtual void unitTest_d2E_div_dsigma2(std::ostream& os = std::cout) const;
    virtual void unitTest_BLeftCoef(std::ostream& os = std::cout) const;
    virtual void unitTest_dE_div_dF(std::ostream& os = std::cout) const;
    virtual void unitTest_dP_div_dF(std::ostream& os = std::cout) const;
};

} // namespace IPC

#endif /* IsotropicEnergy_hpp */
