#include "ribbit-solution.hpp"

int main() {
    std::cout << std::string(60, '=') << std::endl;
    std::cout << "RIBBIT ROUTE PLANNER - TEST SUITE" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
    
    TestRunner runner;
    runner.runAllTests();
    
    return 0;
}

