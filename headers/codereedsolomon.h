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

    GaluaField galuaField_ = GaluaField(3);

    int n_ = 0;

    int k_ = 0;

    void createGenPoly();

    void createCheckMatrix();

    void coder();

    void decoder();

public:
    CodeReedSolomon(GaluaField& gf, int& n, int& k, Vi& message);

    Vi& getMessage();

    Vi& getGenPoly();

    Vi& getCode();

    int& getN();

    int& getK();

};

#endif // CODEREEDSOLOMON_H
