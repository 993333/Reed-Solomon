#include <iostream>
#include <fstream>
#include <vector>
#include <iomanip>
#include <algorithm>
#include "galuafield.h"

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
Vi getGeneratingPolynomial(GaluaField& gf, int n, int k) {
    const int ALPHA = 2;
    Vi genPoly = { 1 };
    for (int j = 0; j < n - k; ++j) {
        int c = gf.pow(ALPHA, j);
        Vi next(genPoly.size() + 1, 0);
        for(int i = 0; i < genPoly.size(); ++i){
            next[i + 1] = gf.addition(genPoly[i], next[i + 1]);
            next[i] = gf.addition(gf.multiplication(genPoly[i], c), next[i]);
        }
        genPoly = move(next);
    }
    reverse(genPoly.begin(), genPoly.end());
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

VVi vectorToMatrix(const Vi& v) {
    VVi m;
    m.reserve(v.size());
    for (int x : v) m.push_back({x});
    return m;
}
VVi getCheckMatrix(GaluaField& gf, int n, int k) {
    const int ALPHA = 2;
    const int q = gf.getSizeGaluaField();
    const int r = n - k;

    VVi h(r, Vi(n, 0));
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < n; ++j) {
            int e = (i * j) % (q - 1);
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
    int sum = 0;
    for(int i = 0 ; i < s.size(); ++i){
        sum += s[i][0];
    }
    if(sum == 0){
        cout << "Ошибок нет!!!\n";
    }else{
        cout << "Ошибки есть\n";
    }

}

int polyDeg(const Vi& p) {
    for (int i = p.size() - 1; i >= 0; --i) {
        if (p[i] != 0) return i;
    }
    return -1; // нулевой многочлен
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
        int x_inv = gf.pow(2, (gf.getSizeGaluaField() - 1 - i) % (gf.getSizeGaluaField() - 1)); // 15 - это размер поля минус 1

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

int main()
{
    ifstream in;
    in.open("input.txt");
    int n = 0, k = 0;
    Vi message;
    if(in.is_open()){
        in >> n >> k;
        for(int i = 0; i < n-k+1; ++i){
            int a = 0;
            in >> a;
            message.push_back(a);
        }
    }else{
        cout << "файл закрыт!!!\n";
    }



    in.close();
    ofstream out;
    out.open("output.txt");
    if (out.is_open()){
        out << "Hello World!" << std::endl;
        for(int el : message){
            out << el << " ";
        }
    }else{
        cout << "файл закрыт\n";
    }
    out.close();

    // кодер
    message = {2, 2, 3};
    n = 7, k = 3;
    GaluaField gf(3);
    Vi gx = getGeneratingPolynomial(gf, n, k);
    Vi cx = makeCode(gf, message, gx);
    cout << "g(x) = ";
    for(auto& el : gx){
        cout << el << " ";
    }
    cout << "\nc(x) = ";
    for(auto& el : cx){
        cout << el << " ";
    }
    // делаем ошибки на позициях 2 и 3
    cx[1] = 3;
    cx[2] = 2;
    cout << '\n';

    // декодер без исправления ошибок
    // Получение проверочной матрицы
    VVi h = getCheckMatrix(gf, n, k);

    print_matrix(h);
    Vi orig_cx = cx;
    reverse(cx.begin(), cx.end());
    VVi cxT = vectorToMatrix(cx);
    VVi syndoroms = matrixMulti(gf, h, cxT);
    for(auto& el: cxT){
        for(auto& el1: el){
            cout << el1;
        }
        cout << '\n';
    }
    print_matrix(syndoroms);
    checkSyndoroms(syndoroms);
    Vi sx = getPolySyndroms(syndoroms);
    auto [lambda, omega] = algorithmEuclid(gf, sx, 2);
    Vi positions = chienSearch(gf, lambda, n);
    Vi velic = forney(gf, omega, lambda, positions);
    Vi corrected_word = orig_cx;
    for (size_t i = 0; i < positions.size(); ++i) {
        int pos = n - 1 - positions[i];
        int mag = velic[i];
        corrected_word[pos] = gf.addition(corrected_word[pos], mag);
        cout << "Исправлена ошибка в позиции " << pos << " на величину " << mag << endl;
    }

    for(auto& el : corrected_word){
        cout << el << " ";
    }
    cout << '\n';

    return 0;
}

// понять что сделала гпт и запистаь в тетрадь по шагам
// Рефакторинг и вывод в файл
// Проверка на 5 примерах
