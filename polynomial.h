#ifndef POLYNOMIAL_H
#define POLYNOMIAL_H

#include <vector>
#include "galuafield.h"


using Vi = std::vector<int>;
using VVi = std::vector<Vi>;


class Polynomial
{
private:
    Vi poly_;
    unsigned int polyDegree_;

    unsigned int calcPolyDegree(Polynomial p);

public:
    Polynomial(const Vi& a);

    Vi& getPoly();

    unsigned int getPolyDegree();


    std::pair<Polynomial, Polynomial> polyDiv(GaluaField& gf, Polynomial& b);

    Polynomial polyMul(GaluaField& gf, Polynomial& b);

    Polynomial polySub(Polynomial& b);





};

#endif // POLYNOMIAL_H
