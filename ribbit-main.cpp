#include "ribbit-tests.hpp"
#include <string>

int main(int argc, char** argv) {
    std::cout << std::string(60, '=') << std::endl;
    std::cout << "RIBBIT ROUTE PLANNER - TEST SUITE" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
    
    TestRunner runner;
    
    if (argc >= 3 && std::string(argv[1]) == "--test") {
        std::string which = argv[2];
        if (which == "held-karp" || which == "hk" || which == "HeldKarp" || which == "testHeldKarpSimpleExample") {
            runner.testHeldKarpSimpleExample();
            return 0;
        }
        // Unknown test selector; fall through to run all tests
    }
    
    runner.runAllTests();
    
    return 0;
}

