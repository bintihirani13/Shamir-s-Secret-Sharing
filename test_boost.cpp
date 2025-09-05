#include <iostream>
#include <boost/multiprecision/cpp_int.hpp>
using namespace boost::multiprecision;

int main() {
    cpp_int big = 1;
    for (int i = 1; i <= 50; i++) {
        big *= i;
    }
    std::cout << "50! = " << big << std::endl;
    return 0;
}
