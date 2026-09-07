#pragma once

#include "volezk.h"
#include <iostream>
#include <fstream>        
#include <sstream> 
#include <iomanip>

using namespace std;
using namespace emp;
using namespace NTL;
using namespace seal;

    /**********************************************************************

                       Implementation of Comparison

	***********************************************************************/



void comp_Test(){

    // set basic parameters for CKKS
    EncryptionParameters parms(scheme_type::ckks);
    size_t poly_modulus_degree = 16384;
    parms.set_poly_modulus_degree(poly_modulus_degree);
    parms.set_coeff_modulus(CoeffModulus::Create(poly_modulus_degree, { 48,48,48,48,48,48,48,48,48}));
    SEALContext context(parms);
    auto& primefields = parms.coeff_modulus();

    // set zkp parameters
    int N = static_cast<int>(poly_modulus_degree);
    int NumFields = 9;
    long * PrimeFields = new long[NumFields];
    long * omega = new long[NumFields];
    int degree[9] = {3,3,3,3, 3, 3,3,3,3}; 
	int num_rvole[9] = {12533763, 24084483, 24084483, 22577155, 13991939, 7438339, 3768323, 1736707, 622595};

    cout << "Scaling field: ";
    cout << primefields[NumFields-1].value() << endl;
    PrimeFields[0] = static_cast<long>(primefields[NumFields-1].value());
    cout << "Other Fields: ";
    for(int i = 0; i < NumFields-1; ++i){
        cout << primefields[i].value() << " ";
        PrimeFields[i+1] = static_cast<long>(primefields[i].value());
    }
    cout << endl;
    auto& context_data = * context.get_context_data(parms.parms_id());
    cout << "NTT roots of scaling field: ";
    auto& ntt_table = context_data.small_ntt_tables()[NumFields-1];
    auto ntt_root = ntt_table.get_root();
    cout << ntt_root << endl;
    omega[0] = static_cast<long>(ntt_root);
    cout << "NTT roots of other fields: ";
    for(int i = 0; i < NumFields-1;++i){
        auto& ntt_table_2 = context_data.small_ntt_tables()[i];
        ntt_root = ntt_table_2.get_root();
        cout << ntt_root << " ";
        omega[i+1] = static_cast<long>(ntt_root);
    }
    cout << endl;


    KeyGenerator keygen(context);
    auto secret_key = keygen.secret_key();
    PublicKey public_key;
    keygen.create_public_key(public_key);
    RelinKeys relin_keys;
    keygen.create_relin_keys(relin_keys);
    GaloisKeys gal_keys;
    keygen.create_galois_keys(gal_keys);
    Encryptor encryptor(context, public_key);
    Evaluator evaluator(context);
    Decryptor decryptor(context, secret_key);

    CKKSEncoder encoder(context);
    size_t slot_count = encoder.slot_count();
    cout << "Number of slots: " << slot_count << endl;

    // generate two input vectors to compare
    vector<double> x(slot_count), y(slot_count);
    for(int i = 0; i < slot_count; ++i){
        x[i] = 2.0;
        y[i] = 1.0;
    }

    // encode and encrypt
    Plaintext plain_x, plain_y;
    double scale = pow(2.0, 48);
    encoder.encode(x, scale, plain_x);
    encoder.encode(y, scale, plain_y);
    Ciphertext encrypted_x;
    encryptor.encrypt(plain_x, encrypted_x);

    // get input for ZK
    auto x0 = encrypted_x.data(0);
    auto x1 = encrypted_x.data(1);
    auto ydata = plain_y.data();

    // compute Enc(z) = Enc(x) - y
    auto cipher_start = clock_start();
    vector<Ciphertext> encrypted_z(55);
    evaluator.sub_plain(encrypted_x, plain_y, encrypted_z[0]); // encrypted_z[0]: depth 0

    Ciphertext ct_tttt = encrypted_z[0];
    
    // Dealing with depth = 1 : compute x**2 
    evaluator.multiply(encrypted_z[0], encrypted_z[0], encrypted_z[1]);
    evaluator.relinearize_inplace(encrypted_z[1], relin_keys);
    evaluator.rescale_to_next_inplace(encrypted_z[1]); // encrypted_z[1]: depth 1, x**2
    
    evaluator.mod_switch_to_inplace(encrypted_z[0], encrypted_z[1].parms_id()); // encrypted_z[0]: depth 1, x**1

    // Dealing with depth = 2; compute x**4, x**3
    evaluator.multiply(encrypted_z[1], encrypted_z[1], encrypted_z[3]);
    evaluator.relinearize_inplace(encrypted_z[3], relin_keys);
    evaluator.rescale_to_next_inplace(encrypted_z[3]); // encrypted_z[3]: depth 2, x**4

    evaluator.multiply(encrypted_z[1], encrypted_z[0], encrypted_z[2]);
    evaluator.relinearize_inplace(encrypted_z[2], relin_keys);
    evaluator.rescale_to_next_inplace(encrypted_z[2]); // encrypted_z[2]: depth 2, x**3

    evaluator.mod_switch_to_inplace(encrypted_z[1], encrypted_z[3].parms_id()); // encrypted_z[1]: depth 2, x**2

    // Dealing with depth = 3; compute x**8, ..., x**5
    for(int i = 8; i >=5; i--){
        int cur_index = i - 1;
        if(i % 2 == 0){
            int prev_index = i/2 -1;
            evaluator.square(encrypted_z[prev_index], encrypted_z[cur_index]);
        }
        else{
            int prev_index = i/2;
            evaluator.multiply(encrypted_z[prev_index], encrypted_z[prev_index-1], encrypted_z[cur_index]);
        }
        evaluator.relinearize_inplace(encrypted_z[cur_index], relin_keys);
        evaluator.rescale_to_next_inplace(encrypted_z[cur_index]); // encrypted_z[cur_index]: depth 3; x**(cur_index+1)
    }

    evaluator.mod_switch_to_inplace(encrypted_z[3], encrypted_z[4].parms_id()); // encrypted_z[3]: depth 3, x**4

    // Dealing with depth = 4; compute x**16, ..., x**9
    for(int i = 16; i >=9; i--){
        int cur_index = i - 1;
        if(i % 2 == 0){
            int prev_index = i/2 -1;
            evaluator.square(encrypted_z[prev_index], encrypted_z[cur_index]);
        }
        else{
            int prev_index = i/2;
            evaluator.multiply(encrypted_z[prev_index], encrypted_z[prev_index-1], encrypted_z[cur_index]);
        }
        evaluator.relinearize_inplace(encrypted_z[cur_index], relin_keys);
        evaluator.rescale_to_next_inplace(encrypted_z[cur_index]); // encrypted_z[cur_index]: depth 4; x**(cur_index+1)
    }

    evaluator.mod_switch_to_inplace(encrypted_z[7], encrypted_z[8].parms_id()); // encrypted_z[7]: depth 4, x**8

    // Dealing with depth = 5; compute x**32, ..., x**17
    for(int i = 32; i >=17; i--){
        int cur_index = i - 1;
        if(i % 2 == 0){
            int prev_index = i/2 -1;
            evaluator.square(encrypted_z[prev_index], encrypted_z[cur_index]);
        }
        else{
            int prev_index = i/2;
            evaluator.multiply(encrypted_z[prev_index], encrypted_z[prev_index-1], encrypted_z[cur_index]);
        }
        evaluator.relinearize_inplace(encrypted_z[cur_index], relin_keys);
        evaluator.rescale_to_next_inplace(encrypted_z[cur_index]); // encrypted_z[cur_index]: depth 5; x**(cur_index+1)
    }

    evaluator.mod_switch_to_inplace(encrypted_z[15], encrypted_z[16].parms_id()); // encrypted_z[15]: depth 5, x**16

    // Dealing with depth = 6; compute x**55, ..., x**33
    for(int i = 55; i >=33; i--){
        int cur_index = i - 1;
        if(i % 2 == 0){
            int prev_index = i/2 -1;
            evaluator.square(encrypted_z[prev_index], encrypted_z[cur_index]);
        }
        else{
            int prev_index = i/2;
            evaluator.multiply(encrypted_z[prev_index], encrypted_z[prev_index-1], encrypted_z[cur_index]);
        }
        evaluator.relinearize_inplace(encrypted_z[cur_index], relin_keys);
        evaluator.rescale_to_next_inplace(encrypted_z[cur_index]); // encrypted_z[cur_index]: depth 6; x**(cur_index+1)
    }

    // Dropping x^31, ... , x to depth = 6
    for(int i = 31; i >=1; i -= 2){
        int cur_index = i -1;
        evaluator.mod_switch_to_inplace(encrypted_z[cur_index], encrypted_z[54].parms_id());
    }
    double seal_time = time_from(cipher_start);

    // coeff[i] stores the coefficient of x**{2i-1}
    vector<double> coeff = {5.94422668923878, -53.498040203149, 417.284713584563, -2483.83758086049, 11591.2420440156, -43625.2200565679, 135350.041713967, 
        -351910.108456314, 776272.2980654, -1466292.11856798, 2387961.45023928, -3369574.06219534, 4133344.18295962, -4415966.00743549, 4111416.62761235,
        -3333342.08303195, 2348491.01304524, -1432776.87014357, 752960.817643015, -338375.104284918, 128747.600654749, -40919.7800530598,
        10663.9426804944, -2219.59954034342, 354.833940122927, -40.9102660377022, 3.02819095489523, -0.108076848895251};

    vector<vector<double>> vec_coeff(28);
    for(int i = 0; i < 28; ++i){
        vec_coeff[i].resize(slot_count);
        for(int j = 0; j < slot_count; ++j){
            vec_coeff[i][j] = coeff[i];
        }
    }
    

    // encode plaintext to depth = 0 
    vector<Plaintext> plain_coeff(28);
    for(int i = 0; i < 28; i ++){
        encoder.encode(vec_coeff[i], scale, plain_coeff[i]);
    }

    // dropping plaintext to depth 0
    for(int i = 0; i < 28; i ++){
        encrypted_z[2*i].scale() = pow(2.0, 47);
        plain_coeff[i].scale() = pow(2.0, 47);
        evaluator.mod_switch_to_inplace(plain_coeff[i], encrypted_z[0].parms_id());
    }

    cipher_start = clock_start();
    for(int i = 0; i < 28; i ++){
        evaluator.multiply_plain_inplace(encrypted_z[2*i], plain_coeff[i]);
    }


    for(int i = 1; i < 28; i++){
        encrypted_z[2*i].scale() = encrypted_z[0].scale();
        evaluator.add_inplace(encrypted_z[0],encrypted_z[2*i]);
    }
    seal_time += time_from(cipher_start);
    cout << "========================= Performance ========================\n";
    cout << "HE time: " << seal_time/1000.0 << " ms\n";
    /*
    Plaintext result_plain;
    decryptor.decrypt(encrypted_z[0], result_plain);
    
    vector<double> results;
    encoder.decode(result_plain, results);
    cout << results[0] << " " << results[1] << endl;
    */

    volezk * ZKP = new volezk(N, NumFields, PrimeFields, omega, degree);

    vector<int> posindex = {0,1,2,3,4,5,6,7,8,8,7,7,0,1,2,3,4,5,6,7,7,6,6,0,1,2,3,4,5,6,7,7,6,6,0,1,2,3,4,5,6,6,5,5,0,1,2,3,4,5,6,6,5,5,0,1,2,3,4,5,6,6,5,5,0,1,2,3,4,5,6,6,5,5,0,1,2,3,4,5,5,4,4,0,1,2,3,4,5,5,4,4,0,1,2,3,4,5,5,4,4,0,1,2,3,4,5,5,4,4,0,1,2,3,4,5,5,4,4,0,1,2,3,4,5,5,4,4,0,1,2,3,4,5,5,4,4,0,1,2,3,4,5,5,4,4,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,4,4,3,3,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2,0,1,2,3,3,2,2};
    int num_mods = posindex.size();
    vector<vector<int>> fieldindex = {{1,2,3,4,5,6,7,8,0},{1,2,3,4,5,6,7,8,0},{1,2,3,4,5,6,7,8,0},{1,2,3,4,5,6,7,8,0},{1,2,3,4,5,6,7,8,0},{1,2,3,4,5,6,7,8,0},{1,2,3,4,5,6,7,8,0},{1,2,3,4,5,6,7,8,0},{1,2,3,4,5,6,7,8,0},{1,2,3,4,5,6,7,8,0},{1,2,3,4,5,6,7,8},{1,2,3,4,5,6,7,8},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7},{1,2,3,4,5,6,7},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7},{1,2,3,4,5,6,7},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6},{1,2,3,4,5,6},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6},{1,2,3,4,5,6},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6},{1,2,3,4,5,6},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6,0},{1,2,3,4,5,6},{1,2,3,4,5,6},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5},{1,2,3,4,5},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5},{1,2,3,4,5},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5},{1,2,3,4,5},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5},{1,2,3,4,5},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5},{1,2,3,4,5},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5},{1,2,3,4,5},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5},{1,2,3,4,5},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5,0},{1,2,3,4,5},{1,2,3,4,5},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3},{1,2,3}};
    vector<int> num_fields;
    for(int i = 0; i < fieldindex.size(); ++i){
        num_fields.emplace_back(fieldindex[i].size());
    }
    
    auto start = clock_start();
    ZKP->trusted_dealer_for_rvole(num_rvole, 334971008); 
    ZKP->preprocessing_other_than_rvole(); 
    ZKP->trusted_dealer_for_EQTMOD(num_mods, posindex, fieldindex, num_fields);
    double prep_time = time_from(start);
    cout << "Prep time: " << prep_time/1000.0 << " ms\n";

    
    

    // prover's action
    double prover_time = 0, verifier_time = 0, proofs_size_bytes = 0;
    // authenticate input
    start = clock_start();
    vec_vec_zz_p x0_auth, x1_auth, y_auth;
    vector<zz_pE*> mactag_x0, mactag_x1, mactag_y;
    vec_vec_zz_p proofs_delta_x0, proofs_delta_x1, proofs_delta_y;
    ZKP->provemsg_Auth(NumFields-1, x0, proofs_delta_x0, x0_auth, mactag_x0);
    ZKP->provemsg_Auth(NumFields-1, x1, proofs_delta_x1, x1_auth, mactag_x1);
    ZKP->provemsg_Auth(NumFields-1, ydata, proofs_delta_y, y_auth, mactag_y);
    prover_time = time_from(start);

    // Fiat-Shamir
    auto fs_start = clock_start();
    int data_for_hash_size = 3*(NumFields-1)*N;
    long * data_for_hash;
    data_for_hash = new long[data_for_hash_size];
    for(int i = 0; i < NumFields-1; ++i){
        ZKP->SwitchMod(i+1);
        for(int j = 0; j < N; ++j){
            data_for_hash[i*N+j] = proofs_delta_x0[i][j]._zz_p__rep;
            data_for_hash[(NumFields-1)*N+ i*N+j] = proofs_delta_x1[i][j]._zz_p__rep;
            data_for_hash[2*(NumFields-1)*N+ i*N+j] = proofs_delta_y[i][j]._zz_p__rep;
        }
    }
    unsigned char prg_seed[32];
    int length_seed = 32; 
    Hash::hash_once(prg_seed, data_for_hash, sizeof(data_for_hash));
    double fs_time = time_from(fs_start);
    prover_time += fs_time;

    start = clock_start();
    // first prove Enc(x) - y
    vec_vec_zz_p z0_auth[55], z1_auth[55];
    vector<zz_pE*> mactag_z0[55], mactag_z1[55];
    z0_auth[0].SetLength(NumFields-1);
    z1_auth[0].SetLength(NumFields-1);
    mactag_z0[0].resize(NumFields-1);
    mactag_z1[0].resize(NumFields-1);
    for(int j = 0; j < NumFields-1; ++j){
        z0_auth[0][j].SetLength(N);
        z1_auth[0][j].SetLength(N);
        mactag_z0[0][j] = new zz_pE[N];
        mactag_z1[0][j] = new zz_pE[N];
    }
    for(int j = 0; j < NumFields-1; ++j){
        int pos = j+1;
		ZKP->SwitchMod(pos);
        for(int k = 0; k < N; ++k){
            sub(z0_auth[0][j][k], x0_auth[j][k], y_auth[j][k]);
            z1_auth[0][j][k] = x1_auth[j][k];
            sub(mactag_z0[0][j][k], mactag_x0[j][k], mactag_y[j][k]);
            mactag_z1[0][j][k] = mactag_x1[j][k];
        }
    }

    auto test0 = ct_tttt.data(0);
    auto test1 = ct_tttt.data(1);
    if(!ZKP->check_computed_results(NumFields-1, test0, z0_auth[0]))
        cout << "z0 is not correctly computed" << endl;
    if(!ZKP->check_computed_results(NumFields-1, test1, z1_auth[0]))
        cout << "z1 is not correctly computed" << endl;
    

    // prove depth1
    proofs pi;
    pi.NumFields = NumFields;
    pi.init();
    auxproofs_mult proofs_mult[55];
    auxproofs_ks proofs_relin[55];
    auxproofs_ms proofs_ms[55];
    vec_vec_zz_p d0_auth[55], d1_auth[55], d2_auth[55];
    vector<zz_pE*> mactag_d0[55], mactag_d1[55], mactag_d2[55];
    vector<auxproofs_mod> proofs_mod(num_mods);

    ZKP->provemsg_ciphertext_mult(NumFields-1, z0_auth[0], z1_auth[0], z0_auth[0], z1_auth[0], mactag_z0[0], mactag_z1[0], mactag_z0[0], mactag_z1[0], prg_seed, 
            length_seed, proofs_mult[1], pi, d0_auth[1], d1_auth[1], d2_auth[1], mactag_d0[1], mactag_d1[1], mactag_d2[1]);

    auto rlk = relin_keys.key(2);
    proofs_relin[1].m = NumFields-1;
    proofs_relin[1].init(); 
    ZKP->provemsg_ciphertext_relin(NumFields-1, d0_auth[1], d1_auth[1], d2_auth[1], mactag_d0[1], mactag_d1[1], mactag_d2[1], prg_seed, length_seed, context, parms, rlk, proofs_relin[1], proofs_mod, pi,
                z0_auth[1], z1_auth[1], mactag_z0[1], mactag_z1[1]);
    
    int ms_fields_1[NumFields-1];
	for(int i = 0; i < NumFields-1; ++i){
		ms_fields_1[i] = i+1;
	}
    vec_vec_zz_p z0_rescaled[55], z1_rescaled[55];
	vector<zz_pE*> mactag_z0_rescaled[55], mactag_z1_rescaled[55];
    ZKP->provemsg_ciphertext_modswitch(ms_fields_1, NumFields-1, z0_auth[1], z1_auth[1], mactag_z0[1], mactag_z1[1], context, parms, prg_seed, length_seed, proofs_ms[1], proofs_mod, pi, 
        z0_rescaled[1], z1_rescaled[1], mactag_z0_rescaled[1], mactag_z1_rescaled[1]);

    ZKP->provemsg_ciphertext_modswitch_drop(NumFields-1, 1, z0_auth[0], z1_auth[0], mactag_z0[0], mactag_z1[0], z0_rescaled[0], z1_rescaled[0], mactag_z0_rescaled[0], mactag_z1_rescaled[0]);

    // prove depth2
    for(int i = 4; i >=3; i--){
        int cur_index = i - 1;
        proofs_relin[cur_index].m = NumFields-2;
        proofs_relin[cur_index].init();

        if(i%2 ==0){
            int prev_index = i/2 - 1;
            ZKP->provemsg_ciphertext_mult(NumFields-2, z0_rescaled[prev_index], z1_rescaled[prev_index], z0_rescaled[prev_index], z1_rescaled[prev_index], mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], 
                mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], prg_seed, length_seed, proofs_mult[cur_index], pi, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], 
                mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index]);
        }
        else{
            int prev_index = i/2;
            ZKP->provemsg_ciphertext_mult(NumFields-2, z0_rescaled[prev_index], z1_rescaled[prev_index], z0_rescaled[prev_index-1], z1_rescaled[prev_index-1], mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], 
                mactag_z0_rescaled[prev_index-1], mactag_z1_rescaled[prev_index-1], prg_seed, length_seed, proofs_mult[cur_index], pi, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], 
                mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index]);

        }

        ZKP->provemsg_ciphertext_relin(NumFields-2, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index], prg_seed, length_seed, 
                context, parms, rlk, proofs_relin[cur_index], proofs_mod, pi,z0_auth[cur_index], z1_auth[cur_index], mactag_z0[cur_index], mactag_z1[cur_index]);
        
        ZKP->provemsg_ciphertext_modswitch(ms_fields_1, NumFields-2, z0_auth[cur_index], z1_auth[cur_index], mactag_z0[cur_index], mactag_z1[cur_index], context, parms, prg_seed, length_seed, proofs_ms[cur_index], proofs_mod, pi, 
                z0_rescaled[cur_index], z1_rescaled[cur_index], mactag_z0_rescaled[cur_index], mactag_z1_rescaled[cur_index]);
    }

    ZKP->provemsg_ciphertext_modswitch_drop_inline(NumFields-2, 1, z0_rescaled[1], z1_rescaled[1], mactag_z0_rescaled[1], mactag_z1_rescaled[1]);

    // prove depth3
    for(int i = 8; i >=5; i--){
        int cur_index = i - 1;
        proofs_relin[cur_index].m = NumFields-3;
        proofs_relin[cur_index].init();

        if(i%2 ==0){
            int prev_index = i/2 - 1;
            ZKP->provemsg_ciphertext_mult(NumFields-3, z0_rescaled[prev_index], z1_rescaled[prev_index], z0_rescaled[prev_index], z1_rescaled[prev_index], mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], 
                mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], prg_seed, length_seed, proofs_mult[cur_index], pi, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], 
                mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index]);
        }
        else{
            int prev_index = i/2;
            ZKP->provemsg_ciphertext_mult(NumFields-3, z0_rescaled[prev_index], z1_rescaled[prev_index], z0_rescaled[prev_index-1], z1_rescaled[prev_index-1], mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], 
                mactag_z0_rescaled[prev_index-1], mactag_z1_rescaled[prev_index-1], prg_seed, length_seed, proofs_mult[cur_index], pi, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], 
                mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index]);

        }

        ZKP->provemsg_ciphertext_relin(NumFields-3, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index], prg_seed, length_seed, 
                context, parms, rlk, proofs_relin[cur_index], proofs_mod, pi,z0_auth[cur_index], z1_auth[cur_index], mactag_z0[cur_index], mactag_z1[cur_index]);
        
        ZKP->provemsg_ciphertext_modswitch(ms_fields_1, NumFields-3, z0_auth[cur_index], z1_auth[cur_index], mactag_z0[cur_index], mactag_z1[cur_index], context, parms, prg_seed, length_seed, proofs_ms[cur_index], proofs_mod, pi, 
                z0_rescaled[cur_index], z1_rescaled[cur_index], mactag_z0_rescaled[cur_index], mactag_z1_rescaled[cur_index]);
    }

    ZKP->provemsg_ciphertext_modswitch_drop_inline(NumFields-3, 1, z0_rescaled[3], z1_rescaled[3], mactag_z0_rescaled[3], mactag_z1_rescaled[3]);

    // prove depth4
    for(int i = 16; i >=9; i--){
        int cur_index = i - 1;
        proofs_relin[cur_index].m = NumFields-4;
        proofs_relin[cur_index].init();

        if(i%2 ==0){
            int prev_index = i/2 - 1;
            ZKP->provemsg_ciphertext_mult(NumFields-4, z0_rescaled[prev_index], z1_rescaled[prev_index], z0_rescaled[prev_index], z1_rescaled[prev_index], mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], 
                mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], prg_seed, length_seed, proofs_mult[cur_index], pi, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], 
                mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index]);
        }
        else{
            int prev_index = i/2;
            ZKP->provemsg_ciphertext_mult(NumFields-4, z0_rescaled[prev_index], z1_rescaled[prev_index], z0_rescaled[prev_index-1], z1_rescaled[prev_index-1], mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], 
                mactag_z0_rescaled[prev_index-1], mactag_z1_rescaled[prev_index-1], prg_seed, length_seed, proofs_mult[cur_index], pi, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], 
                mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index]);

        }

        ZKP->provemsg_ciphertext_relin(NumFields-4, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index], prg_seed, length_seed, 
                context, parms, rlk, proofs_relin[cur_index], proofs_mod, pi,z0_auth[cur_index], z1_auth[cur_index], mactag_z0[cur_index], mactag_z1[cur_index]);
        
        ZKP->provemsg_ciphertext_modswitch(ms_fields_1, NumFields-4, z0_auth[cur_index], z1_auth[cur_index], mactag_z0[cur_index], mactag_z1[cur_index], context, parms, prg_seed, length_seed, proofs_ms[cur_index], proofs_mod, pi, 
                z0_rescaled[cur_index], z1_rescaled[cur_index], mactag_z0_rescaled[cur_index], mactag_z1_rescaled[cur_index]);
    }

    ZKP->provemsg_ciphertext_modswitch_drop_inline(NumFields-4, 1, z0_rescaled[7], z1_rescaled[7], mactag_z0_rescaled[7], mactag_z1_rescaled[7]);

    // prove depth5
    for(int i = 32; i >=17; i--){
        int cur_index = i - 1;
        proofs_relin[cur_index].m = NumFields-5;
        proofs_relin[cur_index].init();

        if(i%2 ==0){
            int prev_index = i/2 - 1;
            ZKP->provemsg_ciphertext_mult(NumFields-5, z0_rescaled[prev_index], z1_rescaled[prev_index], z0_rescaled[prev_index], z1_rescaled[prev_index], mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], 
                mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], prg_seed, length_seed, proofs_mult[cur_index], pi, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], 
                mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index]);
        }
        else{
            int prev_index = i/2;
            ZKP->provemsg_ciphertext_mult(NumFields-5, z0_rescaled[prev_index], z1_rescaled[prev_index], z0_rescaled[prev_index-1], z1_rescaled[prev_index-1], mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], 
                mactag_z0_rescaled[prev_index-1], mactag_z1_rescaled[prev_index-1], prg_seed, length_seed, proofs_mult[cur_index], pi, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], 
                mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index]);

        }

        ZKP->provemsg_ciphertext_relin(NumFields-5, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index], prg_seed, length_seed, 
                context, parms, rlk, proofs_relin[cur_index], proofs_mod, pi,z0_auth[cur_index], z1_auth[cur_index], mactag_z0[cur_index], mactag_z1[cur_index]);
        
        ZKP->provemsg_ciphertext_modswitch(ms_fields_1, NumFields-5, z0_auth[cur_index], z1_auth[cur_index], mactag_z0[cur_index], mactag_z1[cur_index], context, parms, prg_seed, length_seed, proofs_ms[cur_index], proofs_mod, pi, 
                z0_rescaled[cur_index], z1_rescaled[cur_index], mactag_z0_rescaled[cur_index], mactag_z1_rescaled[cur_index]);
    }

    ZKP->provemsg_ciphertext_modswitch_drop_inline(NumFields-5, 1, z0_rescaled[15], z1_rescaled[15], mactag_z0_rescaled[15], mactag_z1_rescaled[15]);

    // prove depth6
    for(int i = 55; i >=33; i--){
        int cur_index = i - 1;
        proofs_relin[cur_index].m = NumFields-6;
        proofs_relin[cur_index].init();

        if(i%2 ==0){
            int prev_index = i/2 - 1;
            ZKP->provemsg_ciphertext_mult(NumFields-6, z0_rescaled[prev_index], z1_rescaled[prev_index], z0_rescaled[prev_index], z1_rescaled[prev_index], mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], 
                mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], prg_seed, length_seed, proofs_mult[cur_index], pi, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], 
                mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index]);
        }
        else{
            int prev_index = i/2;
            ZKP->provemsg_ciphertext_mult(NumFields-6, z0_rescaled[prev_index], z1_rescaled[prev_index], z0_rescaled[prev_index-1], z1_rescaled[prev_index-1], mactag_z0_rescaled[prev_index], mactag_z1_rescaled[prev_index], 
                mactag_z0_rescaled[prev_index-1], mactag_z1_rescaled[prev_index-1], prg_seed, length_seed, proofs_mult[cur_index], pi, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], 
                mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index]);

        }

        ZKP->provemsg_ciphertext_relin(NumFields-6, d0_auth[cur_index], d1_auth[cur_index], d2_auth[cur_index], mactag_d0[cur_index], mactag_d1[cur_index], mactag_d2[cur_index], prg_seed, length_seed, 
                context, parms, rlk, proofs_relin[cur_index], proofs_mod, pi,z0_auth[cur_index], z1_auth[cur_index], mactag_z0[cur_index], mactag_z1[cur_index]);
        
        ZKP->provemsg_ciphertext_modswitch(ms_fields_1, NumFields-6, z0_auth[cur_index], z1_auth[cur_index], mactag_z0[cur_index], mactag_z1[cur_index], context, parms, prg_seed, length_seed, proofs_ms[cur_index], proofs_mod, pi, 
                z0_rescaled[cur_index], z1_rescaled[cur_index], mactag_z0_rescaled[cur_index], mactag_z1_rescaled[cur_index]);
    }


    // prove dropping
    for(int i = 1; i <= 5; i++){
        int start = int(pow(2, i-1));
        int end = int(pow(2, i));
        for(int j = start; j < end; j++){
            if(j%2 == 1){
                ZKP->provemsg_ciphertext_modswitch_drop_inline(NumFields-i-1, 6-i, z0_rescaled[j], z1_rescaled[j], mactag_z0_rescaled[j], mactag_z1_rescaled[j]);
            }
        }
    }

    
    // prove multiply with plaintext
    vec_vec_zz_p z0_final[28], z1_final[28];
    vector<zz_pE*> mactag_z0_final[28], mactag_z1_final[28];
    for(int i = 0; i < 28; ++i){
        z0_final[i].SetLength(NumFields-7);
        z1_final[i].SetLength(NumFields-7);
        mactag_z0_final[i].resize(NumFields-7);
        mactag_z1_final[i].resize(NumFields-7);
        for(int j = 0; j < NumFields-7; ++j){
            z0_final[i][j].SetLength(N);
            z1_final[i][j].SetLength(N);
            mactag_z0_final[i][j] = new zz_pE[N];
            mactag_z1_final[i][j] = new zz_pE[N];
        }

        auto pdata = plain_coeff[i].data();
        ZKP->provemsg_ciphertext_mult_plain(NumFields-7, z0_rescaled[2*i], z1_rescaled[2*i], mactag_z0_rescaled[2*i], mactag_z1_rescaled[2*i], pdata, z0_final[i], z1_final[i], mactag_z0_final[i], mactag_z1_final[i]);
    }

   
    for(int i = 1; i < 28; i++){
        ZKP->provemsg_ciphertext_add_inline(NumFields-7, z0_final[i], z1_final[i], mactag_z0_final[i], mactag_z1_final[i], z0_final[0], z1_final[0], mactag_z0_final[0], mactag_z1_final[0]);
    }

    ZKP->merge_proofs(pi);

    prover_time += time_from(start);
    cout << "prove time: " << prover_time/1000.0 << " ms\n";

    // calculate the proof size
    // authenticate input
    long proofs_size_bits = 3*(NumFields-1)*N*sizeof(long)*8;
    
    for(int i = 1; i < 55; ++i){
        // multiplication proofs
        proofs_size_bits += proofs_mult[i].bits();
        // relin proofs
        proofs_size_bits += proofs_relin[i].bits();
        // modswitch proofs
        proofs_size_bits += proofs_ms[i].bits();
    }
    
	// proofs
	proofs_size_bits += pi.bits();
    for(int j = 0; j < ZKP->consumed_point_mod_prove; ++j){
        proofs_size_bits += proofs_mod[j].bits();
    }
    proofs_size_bytes = proofs_size_bits/8.0;
    cout << "proof size: " << proofs_size_bytes/(1024.0*1024.0) << " Mbytes\n";

	start = clock_start();
    vector<zz_pE*> mackey_x0, mackey_x1, mackey_y;
    ZKP->verifymsg_Auth(NumFields-1, proofs_delta_x0, mackey_x0);
    ZKP->verifymsg_Auth(NumFields-1, proofs_delta_x1, mackey_x1);
    ZKP->verifymsg_Auth(NumFields-1, proofs_delta_y, mackey_y);
    
    // first verify Enc(x) - y
    vector<zz_pE*> mackey_z0[55], mackey_z1[55];
    mackey_z0[0].resize(NumFields-1);
    mackey_z1[0].resize(NumFields-1);
    for(int j = 0; j < NumFields-1; ++j){
        mackey_z0[0][j] = new zz_pE[N];
        mackey_z1[0][j] = new zz_pE[N];
    }

    for(int j = 0; j < NumFields-1; ++j){
        int pos = j+1;
		ZKP->SwitchMod(pos);
        for(int k = 0; k < N; ++k){
            sub(mackey_z0[0][j][k], mackey_x0[j][k], mackey_y[j][k]);
            mackey_z1[0][j][k] = mackey_x1[j][k];
        }
    }
    

    // verify depth1
    vproofs vpi;
    vpi.NumFields = NumFields;
    vpi.init();
    vector<zz_pE*> mackey_d0[55], mackey_d1[55], mackey_d2[55];

    ZKP->verifymsg_ciphertext_mult(NumFields-1, mackey_z0[0], mackey_z1[0], mackey_z0[0], mackey_z1[0], prg_seed, 
            length_seed, proofs_mult[1], vpi, mackey_d0[1], mackey_d1[1], mackey_d2[1]);

    ZKP->verifymsg_ciphertext_relin(NumFields-1, mackey_d0[1], mackey_d1[1], mackey_d2[1], prg_seed, length_seed, context, parms, rlk, proofs_relin[1], proofs_mod, vpi,
                mackey_z0[1], mackey_z1[1]);
    
    
	vector<zz_pE*> mackey_z0_rescaled[55], mackey_z1_rescaled[55];
    ZKP->verifymsg_ciphertext_modswitch(ms_fields_1, NumFields-1, mackey_z0[1], mackey_z1[1], context, parms, prg_seed, length_seed, proofs_ms[1], proofs_mod, vpi, 
        mackey_z0_rescaled[1], mackey_z1_rescaled[1]);

    ZKP->verifymsg_ciphertext_modswitch_drop(NumFields-1, 1, mackey_z0[0], mackey_z1[0], mackey_z0_rescaled[0], mackey_z1_rescaled[0]);


    // verify depth2
    for(int i = 4; i >=3; i--){
        int cur_index = i - 1;

        if(i%2 ==0){
            int prev_index = i/2 - 1;
            ZKP->verifymsg_ciphertext_mult(NumFields-2, mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index],  mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index], prg_seed, length_seed, 
                proofs_mult[cur_index], vpi, mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index]);
        }
        else{
            int prev_index = i/2;
            ZKP->verifymsg_ciphertext_mult(NumFields-2, mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index], 
                mackey_z0_rescaled[prev_index-1], mackey_z1_rescaled[prev_index-1], prg_seed, length_seed, proofs_mult[cur_index], vpi, 
                mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index]);

        }

        ZKP->verifymsg_ciphertext_relin(NumFields-2, mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index], prg_seed, length_seed, 
                context, parms, rlk, proofs_relin[cur_index], proofs_mod, vpi, mackey_z0[cur_index], mackey_z1[cur_index]);
        
        ZKP->verifymsg_ciphertext_modswitch(ms_fields_1, NumFields-2, mackey_z0[cur_index], mackey_z1[cur_index], context, parms, prg_seed, length_seed, proofs_ms[cur_index], proofs_mod, vpi, 
                mackey_z0_rescaled[cur_index], mackey_z1_rescaled[cur_index]);
    }

    ZKP->verifymsg_ciphertext_modswitch_drop_inline(NumFields-2, 1, mackey_z0_rescaled[1], mackey_z1_rescaled[1]);

    // verify depth3
    for(int i = 8; i >=5; i--){
        int cur_index = i - 1;

        if(i%2 ==0){
            int prev_index = i/2 - 1;
            ZKP->verifymsg_ciphertext_mult(NumFields-3, mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index],  mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index], prg_seed, length_seed, 
                proofs_mult[cur_index], vpi, mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index]);
        }
        else{
            int prev_index = i/2;
            ZKP->verifymsg_ciphertext_mult(NumFields-3, mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index], 
                mackey_z0_rescaled[prev_index-1], mackey_z1_rescaled[prev_index-1], prg_seed, length_seed, proofs_mult[cur_index], vpi, 
                mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index]);

        }

        ZKP->verifymsg_ciphertext_relin(NumFields-3, mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index], prg_seed, length_seed, 
                context, parms, rlk, proofs_relin[cur_index], proofs_mod, vpi, mackey_z0[cur_index], mackey_z1[cur_index]);
        
        ZKP->verifymsg_ciphertext_modswitch(ms_fields_1, NumFields-3, mackey_z0[cur_index], mackey_z1[cur_index], context, parms, prg_seed, length_seed, proofs_ms[cur_index], proofs_mod, vpi, 
                mackey_z0_rescaled[cur_index], mackey_z1_rescaled[cur_index]);
    }

    ZKP->verifymsg_ciphertext_modswitch_drop_inline(NumFields-3, 1, mackey_z0_rescaled[3], mackey_z1_rescaled[3]);

    // verify depth4
    for(int i = 16; i >=9; i--){
        int cur_index = i - 1;

        if(i%2 ==0){
            int prev_index = i/2 - 1;
            ZKP->verifymsg_ciphertext_mult(NumFields-4, mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index],  mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index], prg_seed, length_seed, 
                proofs_mult[cur_index], vpi, mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index]);
        }
        else{
            int prev_index = i/2;
            ZKP->verifymsg_ciphertext_mult(NumFields-4, mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index], 
                mackey_z0_rescaled[prev_index-1], mackey_z1_rescaled[prev_index-1], prg_seed, length_seed, proofs_mult[cur_index], vpi, 
                mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index]);

        }

        ZKP->verifymsg_ciphertext_relin(NumFields-4, mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index], prg_seed, length_seed, 
                context, parms, rlk, proofs_relin[cur_index], proofs_mod, vpi, mackey_z0[cur_index], mackey_z1[cur_index]);
        
        ZKP->verifymsg_ciphertext_modswitch(ms_fields_1, NumFields-4, mackey_z0[cur_index], mackey_z1[cur_index], context, parms, prg_seed, length_seed, proofs_ms[cur_index], proofs_mod, vpi, 
                mackey_z0_rescaled[cur_index], mackey_z1_rescaled[cur_index]);
    }

    ZKP->verifymsg_ciphertext_modswitch_drop_inline(NumFields-4, 1, mackey_z0_rescaled[7], mackey_z1_rescaled[7]);

    // verify depth5
    for(int i = 32; i >=17; i--){
        int cur_index = i - 1;

        if(i%2 ==0){
            int prev_index = i/2 - 1;
            ZKP->verifymsg_ciphertext_mult(NumFields-5, mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index],  mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index], prg_seed, length_seed, 
                proofs_mult[cur_index], vpi, mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index]);
        }
        else{
            int prev_index = i/2;
            ZKP->verifymsg_ciphertext_mult(NumFields-5, mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index], 
                mackey_z0_rescaled[prev_index-1], mackey_z1_rescaled[prev_index-1], prg_seed, length_seed, proofs_mult[cur_index], vpi, 
                mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index]);

        }

        ZKP->verifymsg_ciphertext_relin(NumFields-5, mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index], prg_seed, length_seed, 
                context, parms, rlk, proofs_relin[cur_index], proofs_mod, vpi, mackey_z0[cur_index], mackey_z1[cur_index]);
        
        ZKP->verifymsg_ciphertext_modswitch(ms_fields_1, NumFields-5, mackey_z0[cur_index], mackey_z1[cur_index], context, parms, prg_seed, length_seed, proofs_ms[cur_index], proofs_mod, vpi, 
                mackey_z0_rescaled[cur_index], mackey_z1_rescaled[cur_index]);
    }

    ZKP->verifymsg_ciphertext_modswitch_drop_inline(NumFields-5, 1, mackey_z0_rescaled[15], mackey_z1_rescaled[15]);

    // verify depth6
    for(int i = 55; i >=33; i--){
        int cur_index = i - 1;

        if(i%2 ==0){
            int prev_index = i/2 - 1;
            ZKP->verifymsg_ciphertext_mult(NumFields-6, mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index],  mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index], prg_seed, length_seed, 
                proofs_mult[cur_index], vpi, mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index]);
        }
        else{
            int prev_index = i/2;
            ZKP->verifymsg_ciphertext_mult(NumFields-6, mackey_z0_rescaled[prev_index], mackey_z1_rescaled[prev_index], 
                mackey_z0_rescaled[prev_index-1], mackey_z1_rescaled[prev_index-1], prg_seed, length_seed, proofs_mult[cur_index], vpi, 
                mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index]);

        }

        ZKP->verifymsg_ciphertext_relin(NumFields-6, mackey_d0[cur_index], mackey_d1[cur_index], mackey_d2[cur_index], prg_seed, length_seed, 
                context, parms, rlk, proofs_relin[cur_index], proofs_mod, vpi, mackey_z0[cur_index], mackey_z1[cur_index]);
        
        ZKP->verifymsg_ciphertext_modswitch(ms_fields_1, NumFields-6, mackey_z0[cur_index], mackey_z1[cur_index], context, parms, prg_seed, length_seed, proofs_ms[cur_index], proofs_mod, vpi, 
                mackey_z0_rescaled[cur_index], mackey_z1_rescaled[cur_index]);
    }

    // verify dropping
    for(int i = 1; i <= 5; i++){
        int start = int(pow(2, i-1));
        int end = int(pow(2, i));
        for(int j = start; j < end; j++){
            if(j%2 == 1){
                ZKP->verifymsg_ciphertext_modswitch_drop_inline(NumFields-i-1, 6-i,  mackey_z0_rescaled[j], mackey_z1_rescaled[j]);
            }
        }
    }

    // verify multiply with plaintext
    vector<zz_pE*> mackey_z0_final[28], mackey_z1_final[28];
    for(int i = 0; i < 28; ++i){
        mackey_z0_final[i].resize(NumFields-7);
        mackey_z1_final[i].resize(NumFields-7);
        for(int j = 0; j < NumFields-7; ++j){
            mackey_z0_final[i][j] = new zz_pE[N];
            mackey_z1_final[i][j] = new zz_pE[N];
        }

        auto pdata = plain_coeff[i].data();
        ZKP->verifymsg_ciphertext_mult_plain(NumFields-7, mackey_z0_rescaled[2*i], mackey_z1_rescaled[2*i], pdata, mackey_z0_final[i], mackey_z1_final[i]);
    }

   
    for(int i = 1; i < 28; i++){
        ZKP->verifymsg_ciphertext_add_inline(NumFields-7, mackey_z0_final[i], mackey_z1_final[i], mackey_z0_final[0], mackey_z1_final[0]);
    }

    // check proofs
    ZKP->check_merged_proof(vpi, pi);

    verifier_time = time_from(start);
	verifier_time += fs_time;
    cout << "verifier time: " << verifier_time/1000.0 << " ms\n";


    // check the output
    auto test_cur0 = encrypted_z[0].data(0);
    auto test_cur1 = encrypted_z[0].data(1);
    if(!ZKP->check_computed_results(NumFields-7, test_cur0, z0_final[0]))
        cout << "result0 is not correctly computed" << endl;
    if(!ZKP->check_computed_results(NumFields-7, test_cur1, z1_final[0]))
        cout << "result1 is not correctly computed" << endl;

    for(int i = 0; i < NumFields-7; ++i){
		int pos = i+1;
		ZKP->SwitchMod(pos);
		if(!ZKP->check_sVOLE(pos, z0_final[0][i], mactag_z0_final[0][i], mackey_z0_final[0][i], N)){
			cout << "VOLE for z0_final[0] fails at Field[" << pos << "]\n";
		}
		if(!ZKP->check_sVOLE(pos, z1_final[0][i], mactag_z1_final[0][i], mackey_z1_final[0][i], N)){
			cout << "VOLE for z1_final[0] fails at Field[" << pos << "]\n";
		}
	}

    cout << "========================= Numbers of HE operations ========================\n";
    cout << "#Key-Switching: " << ZKP->num_ks << endl;
    cout << "#Mod-Switching (excluding those inside the key-switching): " << ZKP->num_ms - ZKP->num_ks << endl;
    cout << "#Cross-field modulo: " << ZKP->num_mod << endl;
    cout << "#(I)NTT: " << ZKP->num_ntt << endl;

    cout << "========================= RVOLE consumptions ========================\n";
    
    // output the useage of rvole
    for(int i = 0; i < NumFields; ++i){
        cout << "RVOLE consumed over Field[" << i << "] is: " << ZKP->RVOLEconsumed_prove[i] << endl;
    }
    
    cout << "RVOLE consumed over binary field is: " << ZKP->RVOLEconsumed_binary_prove << endl;
}