#pragma once

#include "online/test_example_simple_BGV.h"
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

    switch(choice){
        case 1:
            cout << "BGV-based vHE for ciphertext-ciphertext multiplication test\n";
            BGV_Mult_Test();
            break;
        case 2:
            cout << "BGV-based vHE for matrix-vector multiplication test\n";
            BGV_MatrixVectorMult_Test();
            break;
        case 3:{
            cout << "BGV-based vHE for basic NN test\n";
            // current implementation support NumInputs in {5,10,15,25,50}
            BGV_Basic_NN_Layers_Test(50);
            break;
        };
        default:
            cout << "Invalid Input!" << endl;
    }

    return 0;
}