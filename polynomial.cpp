#include "polynomial.h"

Polynomial::Polynomial(const Vi& a){
    this->poly_ = a;
    this->polyDegree_ = Polynomial::calcPolyDegree(this->poly_);
}

Vi Polynomial::getPoly(){
    this->poly_;
}

int Polynomial::getPolyDegree(){
    this->polyDegree_;
}

// Деление многочленов A на B
std::pair<Polynomial, Polynomial> Polynomial::polyDiv(GaluaField& gf, Polynomial& b) {
    Polynomial r = this->poly;
    int deg_a = this->getPolyDegree();
    int deg_b = b.getPolyDegree();
    int q_size = std::max(0, deg_a - deg_b + 1);
    Vi q(q_size, 0);

    while (r.getPolyDegree() >= deg_b && r.getPolyDegree() >= 0) {
        int deg_r = polyDeg(r);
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
Vi polyMul(GaluaField& gf, const Vi& a, const Vi& b) {
    if (a.empty() || b.empty()) return {};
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
Vi polySub(const Vi& a, const Vi& b) {
    Vi res(max(a.size(), b.size()), 0);
    for (size_t i = 0; i < res.size(); ++i) {
        int va = (i < a.size()) ? a[i] : 0;
        int vb = (i < b.size()) ? b[i] : 0;
        res[i] = va ^ vb;
    }
    // Удаляем незначащие старшие нули
    while (res.size() > 1 && res.back() == 0) res.pop_back();
    return res;
}
