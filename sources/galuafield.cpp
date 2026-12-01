#include "../headers/galuafield.h"
#include "../headers/polynomial.h"

#include "vector"
#include <numeric>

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
    m_ = m;
    sizeGaluaField_ = 1 << m;             // 2^m

    // Неприводимый полином (Тест рабина)
    int q = sizeGaluaField_;
    Vi known; // Сюда копим неприводимые полиномы (как числа)
    bool found = false;
    for (int deg = 1; deg <= m; ++deg) {
        for (int p = (1 << deg) | 1; p < (1 << (deg + 1)); p += 2) {
            bool ok = true;

            for (int d : known) {
                int degD = std::bit_width(static_cast<unsigned int>(d)) - 1; // Степень d
                if (degD > deg / 2) break; // Дальше нет смысла проверять

                // Собираем векторы коэффициентов
                Vi vP, vD;
                for (int i = 0; i <= deg; ++i) vP.push_back((p >> i) & 1);
                for (int i = 0; i <= degD; ++i) vD.push_back((d >> i) & 1);

                // Проверяем остаток от деления
                // Проверяем остаток от деления p на d над GF(2) побитово
                int rem = p;
                while (true) {
                    // Находим текущую степень остатка
                    int deg_rem = 0;
                    int temp = rem;
                    while (temp > 1) {
                        deg_rem++;
                        temp >>= 1;
                    }

                    // Если степень остатка меньше степени делителя или остаток 0, деление закончено
                    if (deg_rem < degD || rem == 0) {
                        break;
                    }

                    // "Вычитаем" (XOR) сдвинутый делитель
                    int shift = deg_rem - degD;
                    rem ^= (d << shift);
                }

                if (rem == 0) {
                    ok = false;
                    break; // Полином поделился без остатка — он приводим
                }
            }

            if (ok) {
                known.push_back(p);
                if (deg == m) {
                    // Нашли нужный полином! Записываем его в поле
                    this->irreducePoly_ = p; // Просто сохраняем число

                    // И заполняем basePoly_ (вектор коэффициентов) для совместимости
                    this->basePoly_.clear();
                    for (int i = 0; i <= m; ++i) {
                        this->basePoly_.push_back((p >> i) & 1);
                    }
                    found = true;
                    break;
                }
            }
        }
    }
    int mask = sizeGaluaField_ - 1;
    int modLow    = irreducePoly_ & mask;            // m(x) без старшего члена

    // 1. Выделяем матрицы
    matrixAdd_.assign(sizeGaluaField_, std::vector<int>(sizeGaluaField_, 0));
    matrixMulti_.assign(sizeGaluaField_, std::vector<int>(sizeGaluaField_, 0));
    matrixPow_.assign(sizeGaluaField_, std::vector<int>(sizeGaluaField_, 0));

    // 2. Таблица сложения (XOR) и 3. Таблица умножения
    for (int i = 0; i < sizeGaluaField_; ++i){
        for (int j = 0; j < sizeGaluaField_; ++j){
            matrixAdd_[i][j] = i ^ j;
            matrixMulti_[i][j] = gfMul(i, j, m, modLow, mask);
        }
    }

    // 4. Таблица степеней: matrixPow_[i][j] = i^j в GF
    for (int i = 0; i < sizeGaluaField_; ++i) {
        int acc = 1;                       // i^0 = 1 (включая 0^0 = 1 по соглашению)
        for (int j = 0; j < sizeGaluaField_; ++j) {
            matrixPow_[i][j] = acc;
            acc = gfMul(acc, i, m, modLow, mask);   // acc *= i
        }
    }

    // 6. Базовый полином
    //basePoly_ = Vi(m, 0);
    //for(int i = 0; i < m; ++i){
    //    basePoly_[i] = matrixPow_[2][i];
    //}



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
    int result = 0;
    while (b > 0) {
        if (b & 1) result ^= a;
        b >>= 1;
        a <<= 1;
        if (a & (1 << m_)) {          // Если степень стала равна m
            a ^= this->irreducePoly_; // Применяем правило редукции!
        }
    }
    return result;
}
#include<iostream>
int GaluaField::pow(int a, int n) const {
    if (a < 0 || a >= sizeGaluaField_ || n < 0) {
        std::cout << "ОШИБКА pow: a=" << a << ", n=" << n << "\n";
        return 0;
    }
    return this->matrixPow_[a][n];
}

int GaluaField::inverseElement(int a) const {
    if (a == 0) return 0; // Обратного к нулю нет
    return this->matrixPow_[a][this->sizeGaluaField_ - 2];
}
int GaluaField::division(int a, int b) const{
    return multiplication(a,inverseElement(b));
}

int GaluaField::primitiveElem() const {
    int q = this->getSizeGaluaField(); // Размер поля (2^m)

    for (int a = 2; a < q; ++a) { // начинаем с 2 (alpha)
        std::set<int> degrees;
        int val = 1;

        // Строим степени a^0, a^1, ..., a^(q-2)
        for (int i = 0; i < q - 1; ++i) {
            degrees.insert(val);
            val = multiplication(val, a); // Умножаем на a
        }

        // Если получили все q-1 уникальных элементов — это примитивный!
        if (degrees.size() == q - 1) {
            return a;
        }
    }
    return -1; // Не нашли (такого не бывает для примитивного полинома)
}

const int& GaluaField::getIrreducePoly() const{
    return this->irreducePoly_;
}

const Vi& GaluaField::getBasePoly() const{
    return this->basePoly_;
}




