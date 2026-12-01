#ifndef POLYNOMIAL_H
#define POLYNOMIAL_H

#include <vector>
#include <algorithm>
#include <string>
#include <fstream>
class GaluaField;

using Vi = std::vector<int>;
using VVi = std::vector<Vi>;


class Polynomial
{
private:
    Vi poly_;

public:
    Polynomial() = default;

    Polynomial(const Vi& a, bool doTrim = true);

    const Vi& getPoly() const {return poly_;}

    int getPolyDegree() const;

    void trim();

    static Polynomial add(const GaluaField& gf, const Polynomial& a, const Polynomial& b);

    static Polynomial sub(const GaluaField& gf, const Polynomial& a, const Polynomial& b);

    static Polynomial mul(const GaluaField& gf, const Polynomial& a, const Polynomial& b);

    static std::pair<Polynomial, Polynomial> div(const GaluaField& gf, const Polynomial& a, const Polynomial& b);

    static std::pair<Polynomial, Polynomial> extendedEuclid(GaluaField& gf, const Polynomial& s, int t);

    static void formatPrintPoly(std::ofstream& out, std::string namePoly, Polynomial poly);

};

#endif // POLYNOMIAL_H
