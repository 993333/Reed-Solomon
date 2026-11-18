#ifndef CODEREEDSOLOMON_H
#define CODEREEDSOLOMON_H

#include<vector>
#include"galuafield.h"
#include"polynomial.h"

using Vi = std::vector<int>;
using VVi = std::vector<std::vector<int>>;

class CodeReedSolomon
{
private:
    Vi message_ = {};

    Vi genPoly_ = {};

    Vi code_ = {};

    GaluaField galuaField_;

    int n_ = 0;

    int k_ = 0;

public:
    CodeReedSolomon(GaluaField& gf, int& n, int& k, Vi& message);

    Vi& createGenPoly();

    VVi& createCheckMatrix();

    Vi& coder();

    Vi& decoder();

    Vi& getMessage();

    Vi& getGenPoly();

    Vi& getCode();

    int& getN();

    int& getK();

};

#endif // CODEREEDSOLOMON_H
