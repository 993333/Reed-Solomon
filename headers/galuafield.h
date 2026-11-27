#ifndef GALUAFIELD_H
#define GALUAFIELD_H

#include <vector>
#include <set>

using Vi = std::vector<int>;
using VVi = std::vector<std::vector<int>>;

class GaluaField
{
private:
    int sizeGaluaField_;

    VVi matrixPow_;

    VVi matrixAdd_;

    VVi matrixMulti_;

    Vi irreducePoly_;

    Vi basePoly_;

public:
    GaluaField(int n);
    ~GaluaField() = default;

    int getSizeGaluaField() const;

    VVi& getMatrixPow();

    VVi& getMatrixAdd();

    VVi& getMatrixMulti();

    const Vi& getIrreducePoly() const;

    const Vi& getBasePoly() const;

    int addition(int a, int b) const;

    int multiplication(int a, int b) const;

    int pow(int a, int n)  const;

    int division(int a, int b) const;

    int inverseElement(int a) const;

    int primitiveElem() const;



};

#endif // GALUAFIELD_H
