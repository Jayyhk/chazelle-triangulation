#pragma once

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
#include <vector>

namespace chazelle::test {

inline void require(bool condition, const char* message) {
    if (!condition) {
        std::fprintf(stderr, "%s\n", message);
        std::abort();
    }
}

struct TestCase {
    std::string name;
    std::function<void()> run;
};

inline int run_cases(int argc, char** argv, const std::vector<TestCase>& cases) {
    if (argc == 2 && std::strcmp(argv[1], "--list") == 0) {
        for (const TestCase& test : cases)
            std::puts(test.name.c_str());
        return 0;
    }
    if (argc == 2) {
        for (const TestCase& test : cases)
            if (test.name == argv[1]) {
                test.run();
                return 0;
            }
        std::fprintf(stderr, "unknown test case %s\n", argv[1]);
        return 2;
    }
    for (const TestCase& test : cases)
        test.run();
    return 0;
}

}
