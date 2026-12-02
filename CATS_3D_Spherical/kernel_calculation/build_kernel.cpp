#include "CATS3D_Spherical.h"
#include <iostream>

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: build_kernel_CATS3D_Spherical EXISTING_OUTPUT_DIRECTORY\n";
        return 2;
    }
    CATS3D_Spherical::BuildKernelCaches(argv[1]);
    return 0;
}
