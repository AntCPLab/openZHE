#pragma once

#include "online/test_example_simple_CKKS.h"
#include "online/test_example_lra_CKKS.h"
#include "online/test_example_comp_CKKS.h"
#include <cstdlib>

using namespace NTL;
using namespace std;
using namespace emp;

int main(int argc, char* argv[]){

    if (argc != 2) {
        cout << "Invalid Input!" << endl;
        return 1;
    }

    int choice = atoi(argv[1]);
    const string filePath = "../test_data/testFile1.txt"; // for lra test

    switch(choice){
        case 1:
            cout << "CKKS-based vHE for ciphertext-ciphertext multiplication test\n";
            Ciphertext_Mult_Test();
            break;
        case 2:
            cout << "CKKS-based vHE for matrix-vector multiplication test\n";
            Ciphertext_MatrixVectorMult_Test();
            break;
        case 3:
            cout << "CKKS-based vHE for basic NN test\n";
            Basic_NN_Layers_Test(5);
            break;
        case 4:
            cout << "CKKS-based vHE for LRA test\n";
            lra_Test(filePath);
            break;
        case 5:
            cout << "CKKS-based vHE for COMP test\n";
            comp_Test();
            break;
        default:
            cout << "Invalid Input!" << endl;
    }




    return 0;
}