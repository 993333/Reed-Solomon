#ifndef CODEREEDSOLOMON_H
#define CODEREEDSOLOMON_H

#include <vector>
#include <bit>
#include "galuafield.h"
#include "polynomial.h"

using Vi = std::vector<int>;
using VVi = std::vector<std::vector<int>>;

class CodeReedSolomon
{
private:

    GaluaField galuaField_ = GaluaField(3);

    int n_ = 0;

    int k_ = 0;

public:
    CodeReedSolomon(GaluaField& gf, int& n, int& k);

    Polynomial getGenPoly();
    Polynomial encodingCode(const Vi& message);
    VVi getCheckMatrix();
    Vi getSyndroms(const VVi& checkMatrix, const Vi& code);
    Vi getBinaryCode(const Vi& code);
    Vi decodeCode(const Vi& code);

    VVi calcMastrovito(int alpha);
    VVi getBinaryCheckMatrix(const VVi& h);

    Polynomial chienSearch(const Polynomial& lambda) const;
    Polynomial forney(const Polynomial& lambda, const Polynomial& omega, const Polynomial& positionsErrors) const;
    Polynomial correctErrors(const Polynomial& code, const Polynomial& magnitudeErrors, const Polynomial& positionsErrors) const;

    int& getN();

    int& getK();

    GaluaField& getGf();

};

#endif // CODEREEDSOLOMON_H
