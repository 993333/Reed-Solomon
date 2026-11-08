#ifndef GALUAFIELD_H
#define GALUAFIELD_H

#include <vector>

using VVi = std::vector<std::vector<int>>;

class GaluaField
{
private:
    int sizeGaluaField_;

    VVi matrixPow_;

    VVi matrixAdd_;

    VVi matrixMulti_;

public:
    GaluaField(int n);
    ~GaluaField() = default;

    int getSizeGaluaField();

    VVi& getMatrixPow();

    VVi& getMatrixAdd();

    VVi& getMatrixMulti();

    int addition(int a, int b);

    int multiplication(int a, int b);

    int pow(int a, int n);

    int division(int a, int b);

    int inverseElement(int a);


};

#endif // GALUAFIELD_H
