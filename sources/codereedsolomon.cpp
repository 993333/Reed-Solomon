#include "../headers/codereedsolomon.h"

CodeReedSolomon::CodeReedSolomon(GaluaField& gf, int& n, int& k){
    n_ = n;
    k_ = k;
    galuaField_ = gf;

}

GaluaField& CodeReedSolomon::getGf(){
    return this->galuaField_;
}

int& CodeReedSolomon::getN(){
    return this->n_;
}

int& CodeReedSolomon::getK(){
    return this->k_;
}

Polynomial CodeReedSolomon::getGenPoly(){
    int ALPHA = galuaField_.primitiveElem();
    Vi genPoly = { 1 };
    for (size_t j = 0; j < n_ - k_; ++j) {
        int c = galuaField_.pow(ALPHA, j);
        Vi next(genPoly.size() + 1, 0);
        for(size_t i = 0; i < genPoly.size(); ++i){
            next[i + 1] = galuaField_.addition(genPoly[i], next[i + 1]);
            next[i] = galuaField_.addition(galuaField_.multiplication(genPoly[i], c), next[i]);
        }
        genPoly = std::move(next);
    }
    return Polynomial(genPoly);
}

Polynomial CodeReedSolomon::encodingCode(const Vi& message){
    Vi gx = this->getGenPoly().getPoly();
    Vi cx = Vi(message.size() + gx.size() - 1, 0);
    for(size_t i = 0; i <= message.size()-1; ++i){
        for(size_t j = 0; j <= gx.size()-1; ++j){
            cx[i + j] = galuaField_.addition(cx[i + j], galuaField_.multiplication(message[i], gx[j]));
        }
    }
    return Polynomial(cx);
}

VVi CodeReedSolomon::getCheckMatrix(){
    const int ALPHA = galuaField_.primitiveElem();
    const int q = galuaField_.getSizeGaluaField();
    const int r = n_ - k_;

    VVi h(r, Vi(n_, 0));
    for (size_t i = 0; i < r; ++i){
        for (size_t j = 0; j < n_; ++j) {
            //int e = (i * (n_ - j - 1)) % (q - 1); - разворачивает
            int e = ((i * j) % (q - 1));
            h[i][j] = galuaField_.pow(ALPHA, e);
        }
    }
    return h;
}

VVi matrixMulti(GaluaField& gf, VVi a, VVi b){
    VVi ans = VVi(a.size(), Vi(b[0].size(), 0));

    for(size_t i = 0; i < ans.size(); ++i){
        for(size_t j = 0; j < ans[0].size(); ++j){
            for(size_t k = 0; k < a[0].size(); ++k){
                ans[i][j] = gf.addition(ans[i][j], gf.multiplication(a[i][k], b[k][j]));

            }
        }
    }
    return ans;
}

VVi vectorToMatrix(const Vi v) {
    VVi m;
    m.reserve(v.size());
    for (int x : v) m.push_back({x});
    return m;
}

Vi matrixToVector(const VVi m) {
    Vi v;
    v.reserve(m.size());
    for(size_t i = 0; i < m.size(); ++i){
        v.push_back(m[i][0]);
    }
    return v;
}

Vi CodeReedSolomon::getSyndroms(const VVi& checkMatrix, const Vi& code){
    VVi codeT = vectorToMatrix(code);
    VVi syndroms = matrixMulti(galuaField_, checkMatrix, codeT);
    return matrixToVector(syndroms);
}

Vi CodeReedSolomon::getBinaryCode(const Vi& code){
    Vi binaryCode;
    int m = std::bit_width(static_cast<unsigned int>(galuaField_.getSizeGaluaField())) - 1;
    for (int symbol : code) {
        for (int bit = m - 1; bit >= 0; --bit) {
            binaryCode.push_back((symbol >> bit) & 1);
        }
    }
    return binaryCode;
}

bool checkSyndroms(const Vi& vectorSyndroms){
    for(size_t i = 0; i < vectorSyndroms.size(); ++i){
        if(vectorSyndroms[i] != 0){
            return true;
        }
    }
    return false;
}

Vi bitsToInts(const Vi& bits, int m){
    Vi vectorInts;
    int numInts = bits.size() / m;
    for(size_t i = 0; i < numInts; ++i){
        int var = 0;
        for(int j = 0; j < m; ++j){
            var = (var << 1) | bits[i * m + j];
        }
        vectorInts.push_back(var);
    }
    return vectorInts;
}
Vi CodeReedSolomon::decodeCode(const Vi& code){
    VVi checkMatrix = this->getCheckMatrix();
    Vi syndroms = this->getSyndroms(checkMatrix, code);

    //VVi checkBinaryMatrix = this->getBinaryCheckMatrix(checkMatrix);
    //Vi binaryCode = this->getBinaryCode(code);
    //Vi binarySyndroms = this->getSyndroms(checkBinaryMatrix, binaryCode);
    //int m = std::bit_width(static_cast<unsigned int>(galuaField_.getSizeGaluaField())) - 1;
    //Vi syndroms = bitsToInts(binarySyndroms, m);

    Polynomial message;
    if(checkSyndroms(syndroms)){
        //std::cout << "ошибки есть\n";
        auto [lambda, omega] = Polynomial::extendedEuclid(galuaField_, Polynomial(syndroms), (n_-k_)/2);
        Polynomial positionsErrors = chienSearch(lambda);
        Polynomial magnitudeErrors = forney(lambda, omega, positionsErrors);
        Polynomial correctCode = correctErrors(code, magnitudeErrors, positionsErrors);
        message = Polynomial::div(galuaField_,  Polynomial(correctCode), this->getGenPoly()).first;
    }
    else{
        //std::cout << "ошибок нет\n";
        message = Polynomial::div(galuaField_,  Polynomial(code), this->getGenPoly()).first;
    }
    return message.getPoly();

}

Polynomial CodeReedSolomon::chienSearch(const Polynomial& lambdaPoly) const{
    Vi positions;
    Vi lambda = lambdaPoly.getPoly();
    // Перебираем все возможные позиции (от 0 до n-1)
    for (int i = 0; i < n_; ++i) {
        // Вычисляем alpha^(-i)
        int x_inv = galuaField_.pow(2, (galuaField_.getSizeGaluaField() - 1 - i) % (galuaField_.getSizeGaluaField() - 1));

        int val = 0;
        // Считаем значение lambda(x_inv) по схеме Горнера
        for (int j = lambda.size() - 1; j >= 0; --j) {
            val = galuaField_.addition(galuaField_.multiplication(val, x_inv), lambda[j]);
        }

        // Если корень, значит ошибка в этой позиции
        if (val == 0) {
            positions.push_back(i);
        }
    }
    return Polynomial(positions, false);
}

Polynomial CodeReedSolomon::forney(const Polynomial& lambdaPoly, const Polynomial& omegaPoly, const Polynomial& positionsErrorsPoly) const{
    Vi magnitudes;
    Vi lambda = lambdaPoly.getPoly();
    Vi omega = omegaPoly.getPoly();
    Vi positionsErrors = positionsErrorsPoly.getPoly();

    // 1. Вычисляем производную Lambda'(x)
    Vi lambda_prime(lambda.size() - 1, 0); // Производная имеет степень на 1 меньше
    for (int i = 1; i < lambda.size(); ++i) {
        if (i % 2 != 0) {
            lambda_prime[i - 1] = lambda[i]; // Коэффициент при x^(i-1)
        }
    }
    // Если derivative получилась короче, чем надо, дополняем нулями
    while (lambda_prime.size() < lambda.size()) lambda_prime.push_back(0);

    // 2. Для каждой найденной позиции считаем величину
    for (int pos : positionsErrors) {
        // X = alpha^pos
        int X = galuaField_.pow(2, pos);
        // X_inv = alpha^(-pos)
        int X_inv = galuaField_.pow(2, (galuaField_.getSizeGaluaField() - 1 - pos) % (galuaField_.getSizeGaluaField() - 1));

        // Считаем Omega(X_inv)
        int omega_val = 0;
        for (int j = omega.size() - 1; j >= 0; --j) {
            omega_val = galuaField_.addition(galuaField_.multiplication(omega_val, X_inv), omega[j]);
        }

        // Считаем Lambda'(X_inv)
        int lambda_prime_val = 0;
        for (int j = lambda_prime.size() - 1; j >= 0; --j) {
            lambda_prime_val = galuaField_.addition(galuaField_.multiplication(lambda_prime_val, X_inv), lambda_prime[j]);
        }

        // Считаем саму величину e = X * Omega(X_inv) / Lambda'(X_inv)
        int numerator = galuaField_.multiplication(X, omega_val);
        int e = galuaField_.division(numerator, lambda_prime_val);

        magnitudes.push_back(e);
    }
    return Polynomial(magnitudes, false);
}

Polynomial CodeReedSolomon::correctErrors(const Polynomial& codePoly, const Polynomial& magnitudeErrorsPoly, const Polynomial& positionsErrorsPoly) const{
    Vi correctCode = codePoly.getPoly();
    Vi magnitudeErrors = magnitudeErrorsPoly.getPoly();
    Vi positionsErrors = positionsErrorsPoly.getPoly();
    for(size_t i = 0; i < positionsErrors.size(); ++i){
        int positionError = positionsErrors[i];
        int magnitudeError = magnitudeErrors[i];
        correctCode[positionError] = galuaField_.addition(correctCode[positionError], magnitudeError);
    }
    return  Polynomial(correctCode, false);
}

VVi CodeReedSolomon::calcMastrovito(int alpha){
    int sizeGf = std::bit_width(static_cast<unsigned int>(galuaField_.getSizeGaluaField())) - 1;
    VVi matrixMastrovito(sizeGf, Vi(sizeGf, 0));
    //Vi basePoly = galuaField_.getBasePoly();
    for(int i = 0; i < sizeGf; ++i){
        for(int j = 0; j < sizeGf; ++j){
            int result = galuaField_.multiplication(alpha, 1 << j);
            for(int k = 0; k < sizeGf; ++k){
                matrixMastrovito[k][j] = (result >> (sizeGf - 1 - k)) & 1;
            }
        }
    }

    return matrixMastrovito;
}

VVi CodeReedSolomon::getBinaryCheckMatrix(const VVi& h){
    int sizeGf = std::bit_width(static_cast<unsigned int>(galuaField_.getSizeGaluaField())) - 1;
    VVi binaryMatrix(sizeGf * h.size(),Vi(sizeGf * h[0].size(),0));
    for(int i = 0; i < h.size(); ++i){
        for(int j = 0; j < h[i].size(); ++j){
            VVi matrixMastrovito = this->calcMastrovito(h[i][j]);
            for(int k = sizeGf * i; k < sizeGf * i + sizeGf; ++k){
                for(int m = sizeGf * j; m < sizeGf * j + sizeGf; ++m){
                    binaryMatrix[k][m] = matrixMastrovito[k - sizeGf * i][m - sizeGf * j];
                }
            }
        }
    }

    return binaryMatrix;
}


