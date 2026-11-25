#ifndef POLYNOMIAL_H
#define POLYNOMIAL_H

#include <vector>
#include <algorithm>
#include "galuafield.h"


using Vi = std::vector<int>;
using VVi = std::vector<Vi>;


class Polynomial
{
private:
    Vi poly_;
    unsigned int polyDegree_;

public:
    Polynomial(const Vi& a);

    Vi& getPoly();

    unsigned int calcPolyDegree();

    unsigned int& getPolyDegree();

    std::pair<Polynomial, Polynomial> polyDiv(GaluaField& gf, Polynomial& b);

    Polynomial polyMul(GaluaField& gf, Polynomial& b);

    Polynomial polySub(Polynomial& poly);

    unsigned int& size();

    int operator[](int& index);




};

#endif // POLYNOMIAL_H
