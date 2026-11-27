#include "../headers/codereedsolomon.h"

CodeReedSolomon::CodeReedSolomon(GaluaField& gf, int& n, int& k, Vi& message){
    message_ = message;
    n_ = n;
    k_ = k;
    galuaField_ = gf;
    CodeReedSolomon::createGenPoly();
    CodeReedSolomon::coder();

}

void CodeReedSolomon::createGenPoly(){
    int ALPHA = galuaField_.primitiveElem();
    Vi genPoly = { 1 };
    for (int j = 0; j < n_ - k_; ++j) {
        int c = galuaField_.pow(ALPHA, j);
        Vi next(genPoly.size() + 1, 0);
        for(int i = 0; i < genPoly.size(); ++i){
            next[i + 1] = galuaField_.addition(genPoly[i], next[i + 1]);
            next[i] = galuaField_.addition(galuaField_.multiplication(genPoly[i], c), next[i]);
        }
        genPoly = std::move(next);
    }
    genPoly_ = genPoly;
}

void CodeReedSolomon::coder(){
    Vi cx = Vi(message_.size() + genPoly_.size() - 1, 0);
    for(int i = 0; i <= message_.size()-1; ++i){
        for(int j = 0; j <= genPoly_.size()-1; ++j){
            cx[i + j] = galuaField_.addition(cx[i + j], galuaField_.multiplication(message_[i], genPoly_[j]));
        }
    }
    this->code_ = cx;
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
