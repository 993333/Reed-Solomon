#include "../headers/galuafield.h"
#include "vector"

static int gfMul(int a, int b, int m, int modLow, int mask) {
    int result = 0;
    int topbit = 1 << (m - 1);
    for (int k = 0; k < m; ++k) {
        if (b & 1) result ^= a;
        bool hi = a & topbit;
        a = (a << 1) & mask;
        if (hi) a ^= modLow;
        b >>= 1;
    }
    return result & mask;
}

GaluaField::GaluaField(int m){

    sizeGaluaField_ = 1 << m;             // 2^m
    int mask        = (1 << m) - 1;       // m единичных бит
    int topbit      = 1 << (m - 1);       // старший значащий бит

    // Модуль-многочлен. Для m=3: x^3+x+1 = 0b1011 = 11, partModule = 3.
    // Для общего m нужен неприводимый многочлен; здесь — пример для m=3.
    int module    = (1 << m) | 3;   // полный m(x)
    int modLow    = module & mask;            // m(x) без старшего члена

    // 1. Выделяем матрицы
    matrixAdd_.assign(sizeGaluaField_, std::vector<int>(sizeGaluaField_, 0));
    matrixMulti_.assign(sizeGaluaField_, std::vector<int>(sizeGaluaField_, 0));
    matrixPow_.assign(sizeGaluaField_, std::vector<int>(sizeGaluaField_, 0));

    // 2. Таблица сложения (XOR)
    for (int i = 0; i < sizeGaluaField_; ++i)
        for (int j = 0; j < sizeGaluaField_; ++j)
            matrixAdd_[i][j] = i ^ j;

    // 3. Таблица умножения
    for (int i = 0; i < sizeGaluaField_; ++i)
        for (int j = 0; j < sizeGaluaField_; ++j)
            matrixMulti_[i][j] = gfMul(i, j, m, modLow, mask);

    // 4. Таблица степеней: matrixPow_[i][j] = i^j в GF
    for (int i = 0; i < sizeGaluaField_; ++i) {
        int acc = 1;                       // i^0 = 1 (включая 0^0 = 1 по соглашению)
        for (int j = 0; j < sizeGaluaField_; ++j) {
            matrixPow_[i][j] = acc;
            acc = gfMul(acc, i, m, modLow, mask);   // acc *= i
        }
    }

    // 5. Неприводимый полином
    //for(int i = 0; i <) - реализовать поиск неприводимого полинома

    // 6. Базовый полином
    basePoly_ = Vi(m, 0);
    for(int i = 0; i < m; ++i){
        basePoly_[i] = matrixPow_[2][i];
    }



}

int GaluaField::getSizeGaluaField() const{
    return this->sizeGaluaField_;
}

VVi& GaluaField::getMatrixPow(){
    return this->matrixPow_;
}

VVi& GaluaField::getMatrixAdd(){
    return this->matrixAdd_;
}

VVi& GaluaField::getMatrixMulti(){
    return this->matrixMulti_;
}

int GaluaField::addition(int a, int b) const{
    return this->matrixAdd_[a][b];
}

int GaluaField::multiplication(int a, int b) const{
    return this->matrixMulti_[a][b];
}

int GaluaField::pow(int a, int n) const{
    return this->matrixPow_[a][n];
}

int GaluaField::division(int a, int b) const{
    return multiplication(a,inverseElement(b));
}

int GaluaField::inverseElement(int a) const{
    return this->matrixPow_[a][this->sizeGaluaField_ - 2];
}

int GaluaField::primitiveElem()  const{
    for(auto& vect: this->matrixPow_){
        std::set<int> degrees;
        for(const int& elVect: vect){
            degrees.insert(elVect);
        }
        if(degrees.size() == vect.size() - 1){
            return vect[1];
        }
    }
    return -1;
}

const Vi& GaluaField::getIrreducePoly() const{
    return this->irreducePoly_;
}

const Vi& GaluaField::getBasePoly() const{
    return this->basePoly_;
}




