#include "polynomial.h"

unsigned int Polynomial::calcPolyDegree(){
    Vi poly = this->poly_;
    for (int i = poly.size() - 1; i >= 0; --i) {
        if (poly[i] != 0)
            return this->polyDegree_ = i;
    }
    return this->polyDegree_ = -1;
}

Polynomial::Polynomial(const Vi& a){
    this->poly_ = a;
    this->polyDegree_ = Polynomial::calcPolyDegree();
}

Vi& Polynomial::getPoly(){
    return this->poly_;
}

unsigned int& Polynomial::size(){
    return (this->poly_).size();
}

int Polynomial::operator[](int& index){
    return this->poly_[index];
}

unsigned int& Polynomial::getPolyDegree(){
    this->calcPolyDegree();
    return this->polyDegree_;
}

// Деление многочленов A на B
std::pair<Polynomial, Polynomial> Polynomial::polyDiv(GaluaField& gf, Polynomial& b) {
    Polynomial r = this->poly_;
    int deg_a = this->getPolyDegree();
    int deg_b = b.getPolyDegree();
    int q_size = std::max(0, deg_a - deg_b + 1);
    Vi q(q_size, 0);

    while (r.getPolyDegree() >= deg_b && r.getPolyDegree() >= 0) {
        int deg_r = this->polyDegree_;
        int sh = deg_r - deg_b;

        // Делим старшие коэффициенты
        int cf = gf.division(r[deg_r], b[deg_b]);
        q[sh] = cf;

        // Вычитаем (в GF это XOR)
        for (int i = 0; i <= deg_b; ++i) {
            r[sh + i] = gf.addition(r[sh + i], gf.multiplication(cf, b[i]));
        }
    }
    return {q, r};
}

// Умножение многочленов
Polynomial Polynomial::polyMul(GaluaField& gf, Polynomial& b) {
    const Vi& a = this->poly_;
    const Vi& b = b.poly_;`
    Vi res(a.size() + b.size() - 1, 0);
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i] == 0) continue;
        for (size_t j = 0; j < b.size(); ++j) {
            res[i + j] = gf.addition(res[i + j], gf.multiplication(a[i], b[j]));
        }
    }
    return res;
}

// Вычитание (XOR) многочленов
Polynomial Polynomial::polySub(Polynomial& poly) {
    const Vi& a = this->poly_;
    const Vi& b = poly.poly_;
    Vi res(std::max(a.size(), b.size()), 0);
    for (size_t i = 0; i < res.size(); ++i) {
        int va = (i < a.size()) ? a[i] : 0;
        int vb = (i < b.size()) ? b[i] : 0;
        res[i] = va ^ vb;
    }
    // Удаляем незначащие старшие нули
    while (res.size() > 1 && res.back() == 0) res.pop_back();
    return Polynomial(res);
}
