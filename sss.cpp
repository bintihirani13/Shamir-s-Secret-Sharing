// sss.cpp
#include <iostream>
#include <string>
#include <vector>
#include <map>
#include <algorithm>
#include <cctype>
#include <stdexcept>

#include <boost/multiprecision/cpp_int.hpp>
using boost::multiprecision::cpp_int;

// ---------- Big Rational using cpp_int ----------
struct BigRat {
    cpp_int num;
    cpp_int den; // always keep den > 0 and fraction reduced

    BigRat(): num(0), den(1) {}
    BigRat(const cpp_int &n): num(n), den(1) {}
    BigRat(const cpp_int &n, const cpp_int &d): num(n), den(d) { normalize(); }

    static cpp_int abs_ci(cpp_int a){ return a >= 0 ? a : -a; }
    static cpp_int gcd_ci(cpp_int a, cpp_int b){
        if (a < 0) a = -a;
        if (b < 0) b = -b;
        while (b != 0){
            cpp_int r = a % b;
            a = b; b = r;
        }
        return a;
    }

    void normalize(){
        if (den == 0) throw std::runtime_error("zero denominator");
        if (den < 0){ den = -den; num = -num; }
        cpp_int g = gcd_ci(abs_ci(num), den);
        if (g != 0 && g != 1){
            num /= g; den /= g;
        }
    }

    BigRat operator+(const BigRat& o) const {
        BigRat r(num*o.den + o.num*den, den*o.den);
        r.normalize(); return r;
    }
    BigRat operator-(const BigRat& o) const {
        BigRat r(num*o.den - o.num*den, den*o.den);
        r.normalize(); return r;
    }
    BigRat operator*(const BigRat& o) const {
        BigRat r(num*o.num, den*o.den);
        r.normalize(); return r;
    }
    BigRat operator/(const BigRat& o) const {
        if (o.num == 0) throw std::runtime_error("divide by zero");
        BigRat r(num*o.den, den*o.num);
        r.normalize(); return r;
    }
};

// ---------- Small JSON reader for the exact expected format ----------
struct ShareStr { int base; std::string val; };

static void skip_ws(const std::string& s, size_t& i){
    while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
}
static std::string read_quoted(const std::string& s, size_t& i){
    if (s[i] != '"') throw std::runtime_error("expected '\"'");
    ++i; std::string out;
    while (i < s.size() && s[i] != '"'){
        out.push_back(s[i++]);
    }
    if (i >= s.size()) throw std::runtime_error("unterminated string");
    ++i;
    return out;
}
static void expect_char(const std::string& s, size_t& i, char c){
    skip_ws(s, i);
    if (i >= s.size() || s[i] != c) throw std::runtime_error(std::string("expected '")+c+"'");
    ++i;
}
static int read_int_token(const std::string& s, size_t& i){
    skip_ws(s,i);
    bool neg=false; if (i<s.size() && s[i]=='-'){ neg=true; ++i; }
    if (i>=s.size() || !std::isdigit(static_cast<unsigned char>(s[i]))) throw std::runtime_error("expected int");
    long long v=0;
    while (i<s.size() && std::isdigit(static_cast<unsigned char>(s[i]))){
        v = v*10 + (s[i]-'0'); ++i;
    }
    return neg ? -v : v;
}

static void parse_input(const std::string& s, int& n, int& k, std::map<long long, ShareStr>& shares){
    size_t i=0; skip_ws(s,i); expect_char(s,i,'{');
    while (true){
        skip_ws(s,i);
        if (i < s.size() && s[i] == '}'){ ++i; break; }
        std::string key = read_quoted(s,i);
        skip_ws(s,i); expect_char(s,i,':'); skip_ws(s,i);

        if (key == "keys"){
            expect_char(s,i,'{');
            for (int t=0; t<2; ++t){
                skip_ws(s,i);
                std::string kk = read_quoted(s,i);
                skip_ws(s,i); expect_char(s,i,':');
                if (kk=="n") n = read_int_token(s,i);
                else if (kk=="k") k = read_int_token(s,i);
                else throw std::runtime_error("unexpected key in keys");
                skip_ws(s,i);
                if (i < s.size() && s[i]==','){ ++i; continue; }
            }
            expect_char(s,i,'}');
        } else {
            // share object
            expect_char(s,i,'{');
            int base=-1; std::string val;
            for (int t=0; t<2; ++t){
                skip_ws(s,i);
                std::string kk = read_quoted(s,i);
                skip_ws(s,i); expect_char(s,i,':'); skip_ws(s,i);
                if (kk=="base"){
                    std::string b = read_quoted(s,i);
                    base = std::stoi(b);
                } else if (kk=="value"){
                    val = read_quoted(s,i);
                } else {
                    throw std::runtime_error("unexpected field in share");
                }
                skip_ws(s,i);
                if (i < s.size() && s[i]==','){ ++i; continue; }
            }
            expect_char(s,i,'}');
            long long x = std::stoll(key);
            shares[x] = ShareStr{base, val};
        }

        skip_ws(s,i);
        if (i < s.size() && s[i]==','){ ++i; continue; }
        if (i < s.size() && s[i]=='}'){ ++i; break; }
    }
}

// ---------- base conversion ----------
static int digit_of(char c){
    if (c>='0' && c<='9') return c-'0';
    if (c>='a' && c<='z') return 10 + (c-'a');
    if (c>='A' && c<='Z') return 10 + (c-'A');
    return 100;
}
static cpp_int from_base(const std::string& s, int base){
    cpp_int acc = 0;
    for (char c : s){
        int d = digit_of(c);
        if (d >= base) throw std::runtime_error("digit out of range for base");
        acc = acc * base + d;
    }
    return acc;
}

// ---------- Lagrange interpolation exact (rational arithmetic) ----------
static BigRat lagrange_eval(const std::vector<long long>& Xs,
                            const std::vector<cpp_int>& Ys,
                            long long X){
    int k = (int)Xs.size();
    BigRat total(0);
    for (int i=0;i<k;++i){
        BigRat term(Ys[i], 1);
        for (int j=0;j<k;++j) if (i!=j){
            BigRat num(X - Xs[j], 1);
            BigRat den(Xs[i] - Xs[j], 1);
            term = term * (num / den);
        }
        total = total + term;
    }
    return total;
}

// ---------- try combinations to find best consistent reconstruction ----------
static void reconstruct(const std::map<long long, cpp_int>& allShares,
                        int k,
                        cpp_int& secret,
                        std::vector<long long>& wrong){
    std::vector<long long> xs;
    std::vector<cpp_int> ys;
    for (auto& p : allShares){ xs.push_back(p.first); ys.push_back(p.second); }
    int n = (int)xs.size();
    if (k > n) throw std::runtime_error("k > n");

    // choose k-of-n: use binary mask and prev_permutation
    std::vector<int> mask(n,0);
    for (int i=0;i<k;++i) mask[i]=1;
    std::sort(mask.begin(), mask.end(), std::greater<int>());

    int best_ok = -1;
    std::vector<long long> best_wrong;
    BigRat best_secret(0);

    do{
        std::vector<long long> Xs;
        std::vector<cpp_int> Ys;
        for (int i=0;i<n;++i) if (mask[i]){ Xs.push_back(xs[i]); Ys.push_back(ys[i]); }

        // evaluate f(0)
        BigRat f0 = lagrange_eval(Xs, Ys, 0);

        // count matches across all shares
        int ok = 0;
        std::vector<long long> cur_wrong;
        for (int i=0;i<n;++i){
            BigRat fx = lagrange_eval(Xs, Ys, xs[i]);
            // match iff fx is integer and equals Ys[i]
            if (fx.den == 1 && fx.num == ys[i]) ++ok;
            else cur_wrong.push_back(xs[i]);
        }

        if (ok > best_ok){
            best_ok = ok;
            best_wrong = cur_wrong;
            best_secret = f0;
            if (ok == n) break; // perfect fit
        }
    } while (std::prev_permutation(mask.begin(), mask.end()));

    if (best_secret.den != 1) throw std::runtime_error("secret is not an integer");
    secret = best_secret.num;
    std::sort(best_wrong.begin(), best_wrong.end());
    wrong = best_wrong;
}

// ---------- API: read JSON string, decode shares, reconstruct ----------
void shamir_from_json(const std::string& json){
    int n=0, k=0;
    std::map<long long, ShareStr> shares_raw;
    parse_input(json, n, k, shares_raw);

    std::map<long long, cpp_int> shares;
    for (auto &p : shares_raw){
        shares[p.first] = from_base(p.second.val, p.second.base);
    }

    cpp_int secret;
    std::vector<long long> wrong;
    reconstruct(shares, k, secret, wrong);

    std::cout << "Secret: " << secret << "\n";
    if (!wrong.empty()){
        std::cout << "Wrong shares: ";
        for (size_t i=0;i<wrong.size();++i){
            if (i) std::cout << ", ";
            std::cout << wrong[i];
        }
        std::cout << "\n";
    } else {
        std::cout << "No wrong shares.\n";
    }
}

// ---------- Demo main with the two testcases ----------
int main(){
    std::string test1 = R"(
    {
        "keys": {
            "n": 4,
            "k": 3
        },
        "1": { "base": "10", "value": "4" },
        "2": { "base": "2",  "value": "111" },
        "3": { "base": "10", "value": "12" },
        "6": { "base": "4",  "value": "213" }
    }
    )";

    std::string test2 = R"(
    {
      "keys": { "n": 10, "k": 7 },
      "1":  { "base": "6",  "value": "13444211440455345511" },
      "2":  { "base": "15", "value": "aed7015a346d635" },
      "3":  { "base": "15", "value": "6aeeb69631c227c" },
      "4":  { "base": "16", "value": "e1b5e05623d881f" },
      "5":  { "base": "8",  "value": "316034514573652620673" },
      "6":  { "base": "3",  "value": "2122212201122002221120200210011020220200" },
      "7":  { "base": "3",  "value": "20120221122211000100210021102001201112121" },
      "8":  { "base": "6",  "value": "20220554335330240002224253" },
      "9":  { "base": "12", "value": "45153788322a1255483" },
      "10": { "base": "7",  "value": "1101613130313526312514143" }
    }
    )";

    std::cout << "Testcase 1:\n";
    shamir_from_json(test1);
    std::cout << "\nTestcase 2:\n";
    shamir_from_json(test2);

    return 0;
}
