#include "../headers/polynomial.h"
#include "../headers/galuafield.h"

Polynomial::Polynomial(const Vi &a, bool doTrim){
    poly_ = a;
    if(doTrim){
        Polynomial::trim();
    }else{
        if(poly_.empty()) {
            poly_.push_back(0);
        }
    }
}


int Polynomial::getPolyDegree() const{
    Vi poly = poly_;
    for (int i = poly.size() - 1; i >= 0; --i) {
        if (poly[i] != 0)
            return i;
    }
    return -1;
}

void Polynomial::trim(){
    while (poly_.size() > 1 && poly_.back() == 0) {
        poly_.pop_back();
    }
    if (poly_.empty()) poly_.push_back(0);
}

Polynomial Polynomial::add(const GaluaField& gf, const Polynomial& a, const Polynomial& b){
    const Vi& polyA = a.getPoly();
    const Vi& polyB = b.getPoly();
    Vi polyResult(std::max(polyA.size(), polyB.size()), 0);
    for(size_t i = 0; i < polyResult.size(); ++i){
        int coefA = (i < polyA.size()) ? polyA[i] : 0;
        int coefB = (i < polyB.size()) ? polyB[i] : 0;
        polyResult[i] = gf.addition(coefA, coefB);
    }
    return Polynomial(polyResult);

}

Polynomial Polynomial::sub(const GaluaField& gf, const Polynomial& a, const Polynomial& b){
    return Polynomial::add(gf,a,b);
}

Polynomial Polynomial::mul(const GaluaField& gf, const Polynomial& a, const Polynomial& b){
    const Vi& polyA = a.getPoly();
    const Vi& polyB = b.getPoly();
    Vi polyResult(polyA.size() + polyB.size() - 1, 0);
    for(size_t i = 0; i < polyA.size(); ++i){
        if(polyA[i] == 0) continue;
        for(size_t j = 0; j < polyB.size(); ++j){
            polyResult[i + j] = gf.addition(polyResult[i + j], gf.multiplication(polyA[i], polyB[j]));
        }
    }
    return Polynomial(polyResult);
}

std::pair<Polynomial, Polynomial> Polynomial::div(const GaluaField& gf, const Polynomial& a, const Polynomial& b){
    const Vi& polyA = a.getPoly();
    const Vi& polyB = b.getPoly();

    int degreeA = a.getPolyDegree();
    int degreeB = b.getPolyDegree();
    int sizeQ = std::max(0, degreeA - degreeB + 1);
    Vi polyQ(sizeQ, 0); // Частное
    Vi polyR = polyA; // Остаток
    int degreeR = degreeA;
    while(Polynomial(polyR).getPolyDegree() >= degreeB && Polynomial(polyR).getPolyDegree() >= 0){

        int shift = degreeR - degreeB;
        int coef = gf.division(polyR[degreeR], polyB[degreeB]);
        polyQ[shift] = coef;
        for(int i = 0; i <= degreeB; ++i){
            polyR[shift + i] = gf.addition(polyR[shift + i], gf.multiplication(coef, polyB[i]));
        }
        while(degreeR >= 0 && polyR[degreeR] == 0) degreeR--;


    }
    return {Polynomial(polyQ), Polynomial(polyR)};
}

std::pair<Polynomial, Polynomial> Polynomial::extendedEuclid(GaluaField& gf, const Polynomial& s, int t){
    const Vi& polyS = s.getPoly();
    int n = polyS.size();
    Vi rPrev(n + 1, 0);
    rPrev[n] = 1;
    Vi rCurr = polyS;
    Vi vPrev = {0};
    Vi vCurr = {1};
    int degRCurr = Polynomial(rCurr).getPolyDegree();
    while(degRCurr >= t){
        auto [q, rNext] = Polynomial::div(gf, Polynomial(rPrev),  Polynomial(rCurr));
        Polynomial qvCurr = Polynomial::mul(gf, q, Polynomial(vCurr));
        Polynomial vNext = Polynomial::sub(gf, Polynomial(vPrev), qvCurr);

        rPrev = rCurr;
        rCurr = rNext.getPoly();

        vPrev = vCurr;
        vCurr = vNext.getPoly();

        degRCurr = Polynomial(rCurr).getPolyDegree();
    }
    Vi lambda = vCurr;
    Vi omega = rCurr;
    if(lambda[0] != 1){
        int coef = gf.division(1, lambda[0]);
        for (auto& el : lambda) el = gf.multiplication(el, coef);
        for (auto& el : omega)  el = gf.multiplication(el, coef);
    }
    return {Polynomial(lambda), Polynomial(omega)};
}

void Polynomial::formatPrintPoly(std::ofstream& out, std::string namePoly, Polynomial poly){
    out << namePoly <<" = ";
    for(const int& el : poly.getPoly()){
        out << el << " ";
    }
    out << '\n';
}

