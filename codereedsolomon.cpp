#include "codereedsolomon.h"
`
CodeReedSolomon::CodeReedSolomon(GaluaField& gf, int& n, int& k, Vi& message){
    Vi generatingPoly = getGeneratingPolynomial(gf, n, k);
    formatPrintPoly("g(x)", generatingPoly);
    Vi codeRS = makeCode(gf, m, generatingPoly);
    formatPrintPoly("c(x)", codeRS);
    formatPrintCode(codeRS);

    return codeRS;
}

Vi& CodeReedSolomon::createGenPoly(GaluaField& gf, int& n, int& k){

}

Vi& CodeReedSolomon::coder(){

}

Vi& CodeReedSolomon::decoder(){

}

Vi& CodeReedSolomon::getMessage(){
    return this->message_;
}

Vi& CodeReedSolomon::getGenPoly(){
    return this->genPoly_;
}

Vi& CodeReedSolomon::getCode(){
    return this->code_;
}

int& CodeReedSolomon::getN(){
    return this->n_;
}

int& CodeReedSolomon::getK(){
    return this->k_;
}
