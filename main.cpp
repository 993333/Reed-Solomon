#include <iostream>
#include <fstream>
#include <vector>
#include <iomanip>
#include <algorithm>
#include <string>
#include <bit>
#include "headers/galuafield.h"
#include "headers/codereedsolomon.h"

using namespace std;

typedef vector<int> Vi;

typedef vector<vector<int>> VVi;

const unsigned int OFFSET = 1;

void print_matrix(VVi matrix, string row_prefix = " ") {
    for (int i = 0; i < matrix.size(); i++) {
        for (int j = 0; j < matrix[i].size(); j++) {
            cout << row_prefix << setw(3) << matrix[i][j] << ' ';
        }
        cout << '\n';
    }
    cout << '\n';
}
/*
void formatPrintPoly(ofstream& out,string namePoly, Polynomial poly){
    out << namePoly <<" = ";
    for(auto& el : poly.getPoly()){
        out << el << " ";
    }
    out << '\n';
}*/

void formatPrintMatrix(ofstream& out, string namePoly, VVi matrix, string row_prefix = " ") {
    out << namePoly <<" =\n";
    for (int i = 0; i < matrix.size(); i++) {
        for (int j = 0; j < matrix[i].size(); j++) {
            out << row_prefix << setw(3) << matrix[i][j] << ' ';
        }
        out << '\n';
    }
    out << '\n';
}

/*
void formatPrintCode(ofstream& out, const Vi& code){
    out << "[";
    for(int i = 0; i < code.size(); ++i){
        out << code[i];
        if(i != code.size() - 1){
            out << ", ";
        }
    }
    out << "]\n";
}*/

VVi vectorToMatrix(const Vi& v) {
    VVi m;
    m.reserve(v.size());
    for (int x : v) m.push_back({x});
    return m;
}


int main()
{
    ifstream in;
    in.open("input.txt");
    int n = 0, k = 0, gf_size = 3, choose = 1;
    Vi message, code;
    if(in.is_open()){
        in >> choose;
        in >> gf_size >> n >> k;
        message = Vi(k, 0);
        if(choose == 1){
            for(int i = 0; i < k; ++i){
                int a = 0;
                in >> a;
                message[i]= a;
            }
        }
        else if(choose == 2){
            for(int i = 0; i < n; ++i){
                int a = 0;
                in >> a;
                code.push_back(a);
            }
        }
    }else{
        cout << "файл не найден!!!\n";
    }
    in.close();

    if(choose == 1){
        GaluaField gf(gf_size);
        CodeReedSolomon codeRS(gf, n, k);
        ofstream out;
        out.open("output.txt");
        if (out.is_open()){
            out << "Неприводимый полином - " << gf.getIrreducePoly() << '\n';
            Polynomial::formatPrintPoly(out, "Порождающий полином g(x)",codeRS.getGenPoly());
            Polynomial::formatPrintPoly(out, "Полином сообщения m(x)",message);
            Polynomial::formatPrintPoly(out, "Код Рида-Соломона c(x)",codeRS.encodingCode(message));
        }
        out.close();
    }
    else if(choose == 2){
        GaluaField gf(gf_size);
        CodeReedSolomon codeRS(gf, n, k);
        Polynomial message = codeRS.decodeCode(code);
        VVi binaryCheckMatrix = codeRS.getBinaryCheckMatrix(codeRS.getCheckMatrix());
        ofstream out;
        out.open("output.txt");
        if (out.is_open()){
            out << "Неприводимый полином - " << gf.getIrreducePoly() << '\n';
            Polynomial::formatPrintPoly(out, "Код Рида-Соломона c(x)", code);
            formatPrintMatrix(out, "Бинаризованная проверочная матрица  h`(x)",codeRS.getBinaryCheckMatrix(codeRS.getCheckMatrix()));
            Polynomial binarySyndroms = codeRS.getSyndroms(binaryCheckMatrix, codeRS.getBinaryCode(code));
            Polynomial::formatPrintPoly(out, "Бинарный полином синдромов s`(x)", binarySyndroms);
            Polynomial syndroms = codeRS.getSyndroms(codeRS.getCheckMatrix(), code);
            Polynomial::formatPrintPoly(out, "Полином синдромов s(x)", syndroms);
            Polynomial::formatPrintPoly(out, "Порождающий полином g(x)",codeRS.getGenPoly());
            auto [lambda, omega] = Polynomial::extendedEuclid(gf, Polynomial(syndroms), (n-k)/2);
            Polynomial positionsErrors = codeRS.chienSearch(lambda);
            Polynomial::formatPrintPoly(out, "Полином позиций ошибок posErr(x)", positionsErrors);
            Polynomial magnitudeErrors = codeRS.forney(lambda, omega, positionsErrors);
            Polynomial::formatPrintPoly(out, "Полином величин ошибок magErr(x)", magnitudeErrors);
            Polynomial::formatPrintPoly(out, "Полином исправленого кода c`(x)", codeRS.correctErrors(code, magnitudeErrors, positionsErrors));
            Polynomial::formatPrintPoly(out, "Полином сообщения m(x)", message);
        }
        out.close();


    }
    else{
        cout << "Ошибка - такой команды нету.";
    }



    return 0;
}



/*
Vi getGeneratingPolynomial(GaluaField& gf, int n, int k) {
    const int ALPHA = gf.primitiveElem();
    cout << "ALPHA = " << ALPHA << '\n';
    Vi genPoly = { 1 };
    for (int j = 0; j < n - k; ++j) {
        int c = gf.pow(ALPHA, j);
        Vi next(genPoly.size() + 1, 0);
        for(int i = 0; i < genPoly.size(); ++i){
            next[i + 1] = gf.addition(genPoly[i], next[i + 1]);
            next[i] = gf.addition(gf.multiplication(genPoly[i], c), next[i]);
        }
        genPoly = std::move(next);
    }
    return genPoly;
}

Vi makeCode(GaluaField& gf, Vi mx, Vi gx){
    Vi cx = Vi(mx.size() + gx.size() - 1, 0);
    for(int i = 0; i <= mx.size()-1; ++i){
        for(int j = 0; j <= gx.size()-1; ++j){
            cx[i + j] = gf.addition(cx[i + j], gf.multiplication(mx[i], gx[j]));
        }
    }
    return cx;
}


VVi getCheckMatrix(GaluaField& gf, int n, int k) {
    const int ALPHA = 2;
    const int q = gf.getSizeGaluaField();
    const int r = n - k;

    VVi h(r, Vi(n, 0));
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < n; ++j) {
            int e = (i * (n - j - 1)) % (q - 1);
            h[i][j] = gf.pow(ALPHA, e);
        }
    return h;
}

VVi matrixMulti(GaluaField& gf, VVi a, VVi b){
    VVi ans = VVi(a.size(), Vi(b[0].size(), 0));

    for(int i = 0; i < ans.size(); ++i){
        for(int j = 0; j < ans[0].size(); ++j){
            for(int k = 0; k < a[0].size(); ++k){
                ans[i][j] = gf.addition(ans[i][j], gf.multiplication(a[i][k], b[k][j]));

            }
        }
    }
    return ans;
}

void checkSyndoroms(VVi& s){
    for(int i = 0 ; i < s.size(); ++i){
        if(s[i][0] != 0){
            cout << "Ошибки есть\n";
            return;

        }
    }
    cout << "Ошибок нет!!!\n";
    return;

}



// Деление многочленов A на B
pair<Vi, Vi> polyDiv(GaluaField& gf, const Vi& a, const Vi& b) {
    Vi r = a;
    int deg_b = polyDeg(b);
    if (deg_b == -1) throw runtime_error("Деление на ноль!");

    int deg_a = polyDeg(a);
    int q_size = max(0, deg_a - deg_b + 1);
    Vi q(q_size, 0);

    while (polyDeg(r) >= deg_b && polyDeg(r) >= 0) {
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

int polyDeg(const Vi& p) {
    for (int i = p.size() - 1; i >= 0; --i) {
        if (p[i] != 0) return i;
    }
    return -1; // нулевой многочлен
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

// Основной алгоритм Евклида
pair<Vi, Vi> algorithmEuclid(GaluaField& gf, const Vi& s, int t) {
    int n = s.size(); // 2t (в нашем случае размер синдромов = 4)

    // Инициализация r_{-1} = x^{2t}, r_0 = S(x)
    Vi r_prev(n + 1, 0);
    r_prev[n] = 1;
    Vi r_curr = s;

    // Инициализация v_{-1} = 0, v_0 = 1
    Vi v_prev = {0};
    Vi v_curr = {1};

    // Пока степень остатка >= t
    while (polyDeg(r_curr) >= t) {
        // 1. Делим r_prev на r_curr
        auto [q, r_next] = polyDiv(gf, r_prev, r_curr);

        // 2. Вычисляем v_next = v_prev + q * v_curr (в GF(2) минус = плюс)
        Vi q_v_curr = polyMul(gf, q, v_curr);
        Vi v_next = polySub(v_prev, q_v_curr);

        // 3. Сдвигаем переменные
        r_prev = r_curr;
        r_curr = r_next;

        v_prev = v_curr;
        v_curr = v_next;
    }

    Vi lambda = v_curr;
    Vi omega = r_curr;

    // Нормировка: делим Lambda на его свободный член, чтобы lambda[0] = 1
    if (lambda[0] != 1) {
        int cf = gf.division(1, lambda[0]);
        for (auto& el : lambda) el = gf.multiplication(el, cf);
        for (auto& el : omega)  el = gf.multiplication(el, cf); // Omega тоже должен масштабироваться!
    }

    return {lambda, omega};
}

// Вычисление величин ошибок (Алгоритм Форни)
Vi forney(GaluaField& gf, const Vi& omega, const Vi& lambda, const Vi& positions) {
    Vi magnitudes;

    // 1. Вычисляем производную Lambda'(x)
    // В GF(2) производная четных степеней равна 0, нечетных - просто коэффициент
    Vi lambda_prime;
    for (int i = 1; i < lambda.size(); ++i) {
        if (i % 2 != 0) {
            lambda_prime.push_back(lambda[i]);
        } else {
            lambda_prime.push_back(0);
        }
    }
    // Если derivative получилась короче, чем надо, дополняем нулями
    while (lambda_prime.size() < lambda.size()) lambda_prime.push_back(0);

    // 2. Для каждой найденной позиции считаем величину
    for (int pos : positions) {
        // X = alpha^pos
        int X = gf.pow(2, pos);
        // X_inv = alpha^(-pos)
        int X_inv = gf.pow(2, (gf.getSizeGaluaField() - 1 - pos) % (gf.getSizeGaluaField() - 1));

        // Считаем Omega(X_inv)
        int omega_val = 0;
        for (int j = omega.size() - 1; j >= 0; --j) {
            omega_val = gf.addition(gf.multiplication(omega_val, X_inv), omega[j]);
        }

        // Считаем Lambda'(X_inv)
        int lambda_prime_val = 0;
        for (int j = lambda_prime.size() - 1; j >= 0; --j) {
            lambda_prime_val = gf.addition(gf.multiplication(lambda_prime_val, X_inv), lambda_prime[j]);
        }

        // Считаем саму величину e = X * Omega(X_inv) / Lambda'(X_inv)
        int numerator = gf.multiplication(X, omega_val);
        int e = gf.division(numerator, lambda_prime_val);

        magnitudes.push_back(e);
    }
    return magnitudes;
}

// Процедура Ченя: возвращает список позиций ошибок (индексов в принятом слове)
Vi chienSearch(GaluaField& gf, const Vi& lambda, int n) {
    Vi positions;
    // Перебираем все возможные позиции (от 0 до n-1)
    for (int i = 0; i < n; ++i) {
        // Вычисляем alpha^(-i)
        int x_inv = gf.pow(2, (gf.getSizeGaluaField() - 1 - i) % (gf.getSizeGaluaField() - 1));

        int val = 0;
        // Считаем значение lambda(x_inv) по схеме Горнера
        for (int j = lambda.size() - 1; j >= 0; --j) {
            val = gf.addition(gf.multiplication(val, x_inv), lambda[j]);
        }

        // Если корень, значит ошибка в этой позиции
        if (val == 0) {
            positions.push_back(i);
        }
    }
    return positions;
}

Vi getPolySyndroms(VVi& s){
    Vi sx(s.size(), 0);
    for(int i = 0; i < s.size(); ++i){
        sx[i] = s[i][0];
    }
    return sx;
}


Vi coder(int& gf_size, int& n, int& k, Vi& m){
    GaluaField gf(gf_size);
    Vi generatingPoly = getGeneratingPolynomial(gf, n, k);
    formatPrintPoly("g(x)", generatingPoly);
    Vi codeRS = makeCode(gf, m, generatingPoly);
    formatPrintPoly("c(x)", codeRS);
    formatPrintCode(codeRS);

    return codeRS;
}

Vi correctError(GaluaField& gf, Vi& c, Vi& v, Vi& p, int& n){
    Vi correct_word = c;
    for (size_t i = 0; i < p.size(); ++i) {
        int pos = p[i];
        int mag = v[i];
        correct_word[pos] = gf.addition(correct_word[pos], mag);
        cout << "Исправлена ошибка в позиции " << pos << " на величину " << mag << endl;
    }
    return correct_word;
}

// Вычисление умножителя Мастровито
VVi calcMastrovito(GaluaField& gf, int& alpha){
    int sizeGf = bit_width(static_cast<unsigned int>(gf.getSizeGaluaField())) - 1;
    VVi matrixMastrovito(sizeGf, Vi(sizeGf, 0));
    Vi basePoly = gf.getBasePoly();
    formatPrintCode(basePoly);
    for(int i = 0; i < sizeGf; ++i){
        for(int j = 0; j < sizeGf; ++j){
            int result = gf.multiplication(alpha, basePoly[j]);
            for(int i = 0; i < sizeGf; ++i){
                // Берем (m - 1 - i)-й бит, чтобы старший бит был сверху
                matrixMastrovito[i][j] = (result >> (sizeGf - 1 - i)) & 1;
            }
        }
    }
    print_matrix(matrixMastrovito);

    return matrixMastrovito;
}

// Вычисления бинаризованной проверочной матрицы
VVi binaryCheckMatrix(GaluaField& gf, VVi& h){
    int sizeGf = bit_width(static_cast<unsigned int>(gf.getSizeGaluaField())) - 1;
    VVi binaryMatrix(sizeGf * h.size(),Vi(sizeGf * h[0].size(),0));
    print_matrix(binaryMatrix);
    for(int i = 0; i < h.size(); ++i){
        for(int j = 0; j < h[i].size(); ++j){
            VVi matrixMastrovito = calcMastrovito(gf,h[i][j]);
            for(int k = sizeGf * i; k < sizeGf * i + sizeGf; ++k){
                for(int m = sizeGf * j; m < sizeGf * j + sizeGf; ++m){
                    binaryMatrix[k][m] = matrixMastrovito[k - sizeGf * i][m - sizeGf * j];
                }
            }
        }
    }

    return binaryMatrix;
}

Vi decoder(int& gf_size, int& n, int& k, Vi& c){
    // декодер без исправления ошибок
    // Получение проверочной матрицы
    GaluaField gf(gf_size);
    VVi h = getCheckMatrix(gf, n, k);
    VVi cxT = vectorToMatrix(c);
    reverse(cxT.begin(), cxT.end());
    VVi syndroms = matrixMulti(gf, h, cxT);
    checkSyndoroms(syndroms);
    Vi sx = getPolySyndroms(syndroms);
    formatPrintPoly("s(x)", sx);

    auto [lambda, omega] = algorithmEuclid(gf, sx, (n-k) / 2);
    Vi positions = chienSearch(gf, lambda, n);
    //formatPrintPoly("Полином позиций ошибок", positions);
    Vi velic = forney(gf, omega, lambda, positions);

    Vi correct_code = correctError(gf, c, velic, positions, n);
    cout << "Код = ";
    formatPrintCode(correct_code);

    auto [message, ostatok] = polyDiv(gf, correct_code, getGeneratingPolynomial(gf, n, k));
    cout << "Сообщение = ";
    formatPrintCode(message);
    print_matrix(binaryCheckMatrix(gf, h));
    return message;
}
*/
