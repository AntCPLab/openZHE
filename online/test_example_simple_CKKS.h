#pragma once

#include "volezk.h"

using namespace std;
using namespace emp;
using namespace NTL;
using namespace seal;

void Ciphertext_Mult_Test(){
    // set basic parameters for CKKS
    EncryptionParameters parms(scheme_type::ckks);
    size_t poly_modulus_degree = 8192;
    parms.set_poly_modulus_degree(poly_modulus_degree);
    parms.set_coeff_modulus(CoeffModulus::Create(poly_modulus_degree, { 48,48,48,48}));
    SEALContext context(parms);
    auto& primefields = parms.coeff_modulus();

    // set zkp parameters
    int N = static_cast<int>(poly_modulus_degree);
    int NumFields = 4;
    long * PrimeFields = new long[NumFields];
    long * omega = new long[NumFields];
    int degree[4] = {3, 3, 3, 3}; 
    int num_rvole[4] = {90115, 180227, 180227, 180227};
    vector<int> posindex = {0,1,2,3,3};
    int num_mods = posindex.size();
    vector<vector<int>> fieldindex = {{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0}};
    vector<int> num_fields;
    num_fields.resize(num_mods, 4);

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
    Encryptor encryptor(context, public_key);
    Evaluator evaluator(context);
    Decryptor decryptor(context, secret_key);

    CKKSEncoder encoder(context);
    size_t slot_count = encoder.slot_count();
    cout << "Number of slots: " << slot_count << endl;
    
    // generate a input vector for plaintext
    vector<double> input_x, input_y;
    input_x.reserve(slot_count);
    input_y.reserve(slot_count);
    double curr_point_x = 1.0;
    double curr_point_y = 2.0;
    double step_size = 1.0;
    for (size_t i = 0; i < slot_count; i++)
    {
        input_x.push_back(curr_point_x);
        input_y.push_back(curr_point_y);
        curr_point_x += step_size;
        curr_point_y += step_size;
    }
    double scale = pow(2.0, 35);
    Plaintext x_plain, y_plain;
    encoder.encode(input_x, scale, x_plain);
    encoder.encode(input_y, scale, y_plain);

    int num_test = 1;
    vector<Ciphertext> x_encrypted, y_encrypted, z_encrypted, z_relin;
    x_encrypted.resize(num_test);
    y_encrypted.resize(num_test);
    z_encrypted.resize(num_test);
    z_relin.resize(num_test);
    
    for(int i = 0; i < num_test; ++i){
        encryptor.encrypt(x_plain, x_encrypted[i]);
        encryptor.encrypt(y_plain, y_encrypted[i]);
    }
    
    
    auto cipher_start = clock_start();

    for(int i = 0; i < num_test; ++i){
        // perform ciphertext multiplications z = x*y
        evaluator.multiply(x_encrypted[i], y_encrypted[i], z_encrypted[i]);
        
        // perform relinearize operation on z
        evaluator.relinearize(z_encrypted[i], relin_keys, z_relin[i]);
    }

    double seal_time = time_from(cipher_start);

    cout << "========================= Performance ========================\n";
    cout << "HE time: " << seal_time/(1000.0*num_test) << " ms\n";

    volezk * ZKP = new volezk(N, NumFields, PrimeFields, omega, degree);
    

    auto start = clock_start();
    ZKP->trusted_dealer_for_rvole(num_rvole, 1925248); 
    ZKP->preprocessing_other_than_rvole(); 
    ZKP->trusted_dealer_for_EQTMOD(num_mods, posindex, fieldindex, num_fields);
    double prep_time = time_from(start);
    cout << "Prep time : " << prep_time/1000.0 << " ms\n";

    // prover's action

    double prover_time = 0, verifier_time = 0, proofs_size_bytes = 0, proofs_size_bytes_mod = 0;
    for(int i = 0; i < num_test; ++i){
        // get ciphertext values of x_encrypted, y_encrypted
        auto x0_ntt = x_encrypted[i].data(0);
        auto x1_ntt = x_encrypted[i].data(1);
        auto y0_ntt = y_encrypted[i].data(0);
        auto y1_ntt = y_encrypted[i].data(1);
        
        start = clock_start();
        vec_vec_zz_p proofs_delta_x0, proofs_delta_x1, proofs_delta_y0, proofs_delta_y1;
        // authenticate inputs, get [x0] [x1] [y0] [y1]
        vec_vec_zz_p x0_auth, x1_auth, y0_auth, y1_auth;
        vector<zz_pE*> mactag_x0_ptr, mactag_x1_ptr, mactag_y0_ptr, mactag_y1_ptr;
        ZKP->provemsg_Auth(NumFields-1, x0_ntt, proofs_delta_x0, x0_auth, mactag_x0_ptr);
        ZKP->provemsg_Auth(NumFields-1, x1_ntt, proofs_delta_x1, x1_auth, mactag_x1_ptr);
        ZKP->provemsg_Auth(NumFields-1, y0_ntt, proofs_delta_y0, y0_auth, mactag_y0_ptr);
        ZKP->provemsg_Auth(NumFields-1, y1_ntt, proofs_delta_y1, y1_auth, mactag_y1_ptr);


        // Fiat-Shamir
        int data_for_hash_size = 4*(NumFields-1)*N;
        long data_for_hash[data_for_hash_size];
        for(int i = 0; i < NumFields-1; ++i){
            ZKP->SwitchMod(i+1);
            for(int j = 0; j < N; ++j){
                data_for_hash[i*N+j] = proofs_delta_x0[i][j]._zz_p__rep;
                data_for_hash[(NumFields-1)*N+ i*N+j] = proofs_delta_x1[i][j]._zz_p__rep;
                data_for_hash[2*(NumFields-1)*N+ i*N+j] = proofs_delta_y0[i][j]._zz_p__rep;
                data_for_hash[3*(NumFields-1)*N+ i*N+j] = proofs_delta_y1[i][j]._zz_p__rep;
            }
        }
        unsigned char prg_seed[32];
        int length_seed = 32; 
        Hash::hash_once(prg_seed, data_for_hash, sizeof(data_for_hash));

        
        // prove "ckks.multiply"
        vec_vec_zz_p d0_auth, d1_auth, d2_auth;
        vector<zz_pE*> mactag_d0_ptr, mactag_d1_ptr, mactag_d2_ptr;
        auxproofs_mult proofs_mult;
        proofs pi;
        pi.NumFields = NumFields;
        pi.init();
        ZKP->provemsg_ciphertext_mult(NumFields-1, x0_auth, x1_auth, y0_auth, y1_auth, mactag_x0_ptr, mactag_x1_ptr, mactag_y0_ptr, mactag_y1_ptr, prg_seed, length_seed, proofs_mult, pi,
                d0_auth, d1_auth, d2_auth, mactag_d0_ptr, mactag_d1_ptr, mactag_d2_ptr);
        

        // prove "ckks.relin"
    
        vec_vec_zz_p z0_auth, z1_auth;
        vector<zz_pE*> mactag_z0, mactag_z1;
        auxproofs_ks proofs_ks;
        vector<auxproofs_mod> proofs_mod(num_mods);
        proofs_ks.m = NumFields-1;
        proofs_ks.init();
        auto rlk = relin_keys.key(2);
        ZKP->provemsg_ciphertext_relin(NumFields-1, d0_auth, d1_auth, d2_auth, mactag_d0_ptr, mactag_d1_ptr, mactag_d2_ptr, prg_seed, length_seed, context, parms, rlk, proofs_ks, proofs_mod, pi,
                z0_auth, z1_auth, mactag_z0, mactag_z1);

        // merge proofs
        ZKP->merge_proofs(pi);

        prover_time += time_from(start);


        // calculate the proof size
        if(i == 0){
            // authenticate input
            long proofs_size_bits = 4*(NumFields-1)*N*sizeof(long)*8;
            // multiplication proofs
            proofs_size_bits += proofs_mult.bits();
            // relin proofs
            proofs_size_bits += proofs_ks.bits();
            proofs_size_bits += pi.bits();
            for(int j = 0; j < ZKP->consumed_point_mod_prove; ++j){
                proofs_size_bits += proofs_mod[j].bits();
                proofs_size_bytes_mod += proofs_mod[j].bits()/8.0;
            }

            proofs_size_bytes = proofs_size_bits/8.0;
        }



        // verifier's action
        start = clock_start();
        vector<zz_pE*> mackey_x0_ptr, mackey_x1_ptr, mackey_y0_ptr, mackey_y1_ptr;
        ZKP->verifymsg_Auth(NumFields-1, proofs_delta_x0, mackey_x0_ptr);
        ZKP->verifymsg_Auth(NumFields-1, proofs_delta_x1, mackey_x1_ptr);
        ZKP->verifymsg_Auth(NumFields-1, proofs_delta_y0, mackey_y0_ptr);
        ZKP->verifymsg_Auth(NumFields-1, proofs_delta_y1, mackey_y1_ptr);

        // Fiat-Shamir
        int vdata_for_hash_size = 4*(NumFields-1)*N;
        long vdata_for_hash[vdata_for_hash_size];
        for(int i = 0; i < NumFields-1; ++i){
            ZKP->SwitchMod(i+1);
            for(int j = 0; j < N; ++j){
                vdata_for_hash[i*N+j] = proofs_delta_x0[i][j]._zz_p__rep;
                vdata_for_hash[(NumFields-1)*N+ i*N+j] = proofs_delta_x1[i][j]._zz_p__rep;
                vdata_for_hash[2*(NumFields-1)*N+ i*N+j] = proofs_delta_y0[i][j]._zz_p__rep;
                vdata_for_hash[3*(NumFields-1)*N+ i*N+j] = proofs_delta_y1[i][j]._zz_p__rep;
            }
        }
        unsigned char vprg_seed[32];
        int vlength_seed = 32; 
        Hash::hash_once(vprg_seed, vdata_for_hash, sizeof(vdata_for_hash));


        // verify "ckks.multiply"
        vector<zz_pE*> mackey_d0_ptr, mackey_d1_ptr, mackey_d2_ptr;
        vproofs vpi;
        vpi.NumFields = NumFields;
        vpi.init();
        ZKP->verifymsg_ciphertext_mult(NumFields-1, mackey_x0_ptr, mackey_x1_ptr, mackey_y0_ptr, mackey_y1_ptr, vprg_seed, vlength_seed, proofs_mult, vpi, mackey_d0_ptr, mackey_d1_ptr, mackey_d2_ptr);

        // verify "ckks.relin"
        vector<zz_pE*> mackey_z0, mackey_z1;
        ZKP->verifymsg_ciphertext_relin(NumFields-1, mackey_d0_ptr, mackey_d1_ptr, mackey_d2_ptr, 
                        vprg_seed, vlength_seed, context, parms, rlk, proofs_ks, proofs_mod, vpi, mackey_z0, mackey_z1);


        // check proofs
        ZKP->check_merged_proof(vpi, pi);

        verifier_time += time_from(start);

        // the following codes are for debug
        auto seal_results0 = z_relin[i].data(0);
        auto seal_results1 = z_relin[i].data(1);
        if(!ZKP->check_computed_results(NumFields-1, seal_results0, z0_auth)){
            cout << "z0_auth is not correctly computed!\n";
        }
        if(!ZKP->check_computed_results(NumFields-1, seal_results1, z1_auth)){
            cout << "z1_auth is not correctly computed!\n";
        }
        for(int i = 0; i < NumFields-1; ++i){
            ZKP->SwitchMod(i+1);
            if(!ZKP->check_sVOLE(i+1, z0_auth[i], mactag_z0[i], mackey_z0[i], N)){
                cout << "VOLE check for z0 fails at Field " << i << endl;
            }
            if(!ZKP->check_sVOLE(i+1, z1_auth[i], mactag_z1[i], mackey_z1[i], N)){
                cout << "VOLE check for z1 fails at Field " << i << endl;
            }
        }
    }
    
    cout << "prover time: " << prover_time/(1000.0*num_test) << " ms\n";
    cout << "verifier time: " << verifier_time/(1000.0*num_test) << " ms\n";
    cout << "proof size: " << proofs_size_bytes/(1024.0*1024.0) << " MB\n";

    // cout << "prover time (mod): " << ZKP->mod_time_prover/(1000.0*num_test) << " ms\n";
    // cout << "verifier time (mod): " << ZKP->mod_time_verifier/(1000.0*num_test) << " ms\n";
    // cout << "proof size (mod): " << proofs_size_bytes_mod/(1024.0*1024.0) << " MB\n";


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

void Ciphertext_MatrixVectorMult_Test(){
    // set basic parameters for CKKS
    EncryptionParameters parms(scheme_type::ckks);
    size_t poly_modulus_degree = 8192;
    parms.set_poly_modulus_degree(poly_modulus_degree);
    parms.set_coeff_modulus(CoeffModulus::Create(poly_modulus_degree, { 48, 48, 48, 48}));
    SEALContext context(parms);
    auto& primefields = parms.coeff_modulus();

    // set zkp parameters
    int N = static_cast<int>(poly_modulus_degree);
    int NumFields = 4;
    long * PrimeFields = new long[NumFields];
    long * omega = new long[NumFields];
    int degree[4] = {3, 3, 3, 3}; 
    int num_rvole[4] = {1351683, 2129923, 2129923, 2129923};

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
    
    // generate a input vector for plaintext
    vector<double> input_x, input_y;
    input_x.reserve(slot_count);
    input_y.reserve(slot_count);
    double curr_point_x = 1.0;
    double curr_point_y = 2.0;
    double step_size = 1.0;
    for (size_t i = 0; i < slot_count; i++)
    {
        input_x.push_back(curr_point_x);
        input_y.push_back(curr_point_y);
        curr_point_x += step_size;
        curr_point_y += step_size;
    }
    double scale = pow(2.0, 44);

    
    int dimension = 8;
    int num = slot_count/dimension;
    vector<Plaintext> matrix_plain(dimension);
    vector<Ciphertext> matrix_encrypted(dimension);
    Plaintext vector_plain;
    Ciphertext vector_encrypted;
    for(int i = 0; i < dimension; ++i){
        encoder.encode(input_x, scale, matrix_plain[i]);
        encryptor.encrypt(matrix_plain[i], matrix_encrypted[i]);
    }
    encoder.encode(input_y, scale, vector_plain);
    encryptor.encrypt(vector_plain, vector_encrypted);

    // get input for zk
    vector<Ciphertext> matrix_encrypted_original = matrix_encrypted;
    Ciphertext vector_encrypted_original =  vector_encrypted;
    auto vec_coe0 = vector_encrypted_original.data(0);
    auto vec_coe1 = vector_encrypted_original.data(1);
    vector<uint64_t*> mat_coe0(dimension), mat_coe1(dimension);
    for(int i = 0; i < dimension; ++i){
        mat_coe0[i] = matrix_encrypted_original[i].data(0);
        mat_coe1[i] = matrix_encrypted_original[i].data(1);
    }

    Ciphertext ans_encrypted;
    auto seal_start = clock_start();
    evaluator.multiply_inplace(matrix_encrypted[0], vector_encrypted);
    evaluator.relinearize(matrix_encrypted[0], relin_keys, ans_encrypted);
    for(int i = 1; i < dimension; ++i){
        evaluator.rotate_vector_inplace(vector_encrypted, num, gal_keys);
        evaluator.multiply_inplace(matrix_encrypted[i], vector_encrypted);
        evaluator.relinearize_inplace(matrix_encrypted[i], relin_keys);
        evaluator.add_inplace(ans_encrypted, matrix_encrypted[i]);
    }
    
    double seal_time = time_from(seal_start);
    cout << "========================= Performance ========================\n";
    cout << "HE time: " << seal_time/(1000.0) << " ms\n";

    volezk * ZKP = new volezk(N, NumFields, PrimeFields, omega, degree);
   

    
    vector<int> posindex;
    for(int i = 0; i < 15; i++){
        posindex.emplace_back(0);
        posindex.emplace_back(1);
        posindex.emplace_back(2);
        posindex.emplace_back(3);
        posindex.emplace_back(3);
    }

    int num_mods = posindex.size();
    vector<vector<int>> fieldindex(num_mods, {1,2,3,0});
    vector<int> num_fields;
    for(int i = 0; i < fieldindex.size(); ++i){
        num_fields.emplace_back(fieldindex[i].size());
    }

    auto start = clock_start();
    ZKP->trusted_dealer_for_rvole(num_rvole, 28876928);
    ZKP->preprocessing_other_than_rvole(); 
    ZKP->trusted_dealer_for_EQTMOD(num_mods, posindex, fieldindex, num_fields);
    double prep_time = time_from(start);
    cout << "Prep time: " << prep_time/1000.0 << " ms\n";

    // prover's action
    start = clock_start();
    // authenticate inputs
    vec_vec_zz_p mat0_auth[dimension], mat1_auth[dimension], vec0_auth, vec1_auth;
    vector<zz_pE*> mactag_mat0[dimension], mactag_mat1[dimension], mactag_vec0, mactag_vec1;
    vec_vec_zz_p proofs_delta_mat0[dimension], proofs_delta_mat1[dimension], proofs_delta_vec0, proofs_delta_vec1;
    ZKP->provemsg_Auth(NumFields-1, vec_coe0, proofs_delta_vec0, vec0_auth, mactag_vec0);
    ZKP->provemsg_Auth(NumFields-1, vec_coe1, proofs_delta_vec1, vec1_auth, mactag_vec1);
    for(int i = 0; i < dimension; ++i){
        ZKP->provemsg_Auth(NumFields-1, mat_coe0[i], proofs_delta_mat0[i], mat0_auth[i], mactag_mat0[i]);
        ZKP->provemsg_Auth(NumFields-1, mat_coe1[i], proofs_delta_mat1[i], mat1_auth[i], mactag_mat1[i]);
    }
    
    // Fiat-Shamir
    auto fs_start = clock_start();
    int data_for_hash_size = (2+2*dimension)*(NumFields-1)*N;
    long * data_for_hash;
    data_for_hash = new long[data_for_hash_size];
    for(int i = 0; i < NumFields-1; ++i){
        ZKP->SwitchMod(i+1);
        for(int j = 0; j < N; ++j){
            data_for_hash[i*N+j] = proofs_delta_vec0[i][j]._zz_p__rep;
            data_for_hash[(NumFields-1)*N+ i*N+j] = proofs_delta_vec1[i][j]._zz_p__rep;
            for(int k = 0; k < dimension; ++k){
                data_for_hash[(2*k+2)*(NumFields-1)*N+ i*N+j] = proofs_delta_mat0[k][i][j]._zz_p__rep;
                data_for_hash[(2*k+3)*(NumFields-1)*N+ i*N+j] = proofs_delta_mat1[k][i][j]._zz_p__rep;
            }
        }
    }
    unsigned char prg_seed[32];
    int length_seed = 32; 
    Hash::hash_once(prg_seed, data_for_hash, sizeof(data_for_hash));
    double fs_time = time_from(fs_start);

    proofs pi;
    pi.NumFields = NumFields;
    pi.init();
    auxproofs_mult proofs_mult[dimension];
    auxproofs_ks proofs_relin[dimension], proofs_rotate[dimension];
    for(int i = 0; i < dimension; ++i){
        proofs_relin[i].m = NumFields-1;
        proofs_rotate[i].m = NumFields-1;
        proofs_relin[i].init();
        proofs_rotate[i].init();
    }
    auto rlk = relin_keys.key(2);
    vector<auxproofs_mod> proofs_mod(num_mods);

    vec_vec_zz_p z0_auth, z1_auth;
    vector<zz_pE*> mactag_z0, mactag_z1;
    vec_vec_zz_p temp0_auth, temp1_auth;
    vector<zz_pE*> mactag_temp0, mactag_temp1;
    for(int i = 0; i < dimension; ++i){
        // "ckks.rotate"
        if(i != 0){
            ZKP->provemsg_ciphertext_rotate(NumFields-1, vec0_auth, vec1_auth, mactag_vec0, mactag_vec1, num, prg_seed, length_seed, context, parms, gal_keys, proofs_rotate[i], proofs_mod, pi, vec0_auth, vec1_auth, mactag_vec0, mactag_vec1);
        }
        
        // "ckks.mult"
        vec_vec_zz_p d0_auth, d1_auth, d2_auth;
        vector<zz_pE*> mactag_d0, mactag_d1, mactag_d2;
        ZKP->provemsg_ciphertext_mult(NumFields-1, mat0_auth[i], mat1_auth[i], vec0_auth, vec1_auth, mactag_mat0[i], mactag_mat1[i], mactag_vec0, mactag_vec1, 
                prg_seed, length_seed, proofs_mult[i], pi, d0_auth, d1_auth, d2_auth, mactag_d0, mactag_d1, mactag_d2);
        
        // "ckks.relin"
        if(i == 0){
            ZKP->provemsg_ciphertext_relin(NumFields-1, d0_auth, d1_auth, d2_auth, mactag_d0, mactag_d1, mactag_d2, prg_seed, length_seed, context, parms, rlk, proofs_relin[i], proofs_mod, pi,
                z0_auth, z1_auth, mactag_z0, mactag_z1);
        }
        else{
            ZKP->provemsg_ciphertext_relin(NumFields-1, d0_auth, d1_auth, d2_auth, mactag_d0, mactag_d1, mactag_d2, prg_seed, length_seed, context, parms, rlk, proofs_relin[i], proofs_mod, pi,
                temp0_auth, temp1_auth, mactag_temp0, mactag_temp1);
        }
         
        // "ckks.add"
        if(i != 0){
            ZKP->provemsg_ciphertext_add_inline(NumFields-1, temp0_auth, temp1_auth, mactag_temp0, mactag_temp1, z0_auth, z1_auth, mactag_z0, mactag_z1);
        }
    }

    ZKP->merge_proofs(pi);

    double prover_time = time_from(start);
    cout << "prover time: " << prover_time/(1000.0) << " ms\n";


    // calculate proof size:
    long proofs_size_bits = 0;
    for(int i = 0; i < dimension; ++i){
        if(i != 0){
            proofs_size_bits += proofs_rotate[i].bits();
        }
        proofs_size_bits += proofs_relin[i].bits();
    }
    proofs_size_bits += pi.bits();
    for(int j = 0; j < ZKP->consumed_point_mod_prove; ++j){
        proofs_size_bits += proofs_mod[j].bits();
    }

    double proofs_size_bytes = proofs_size_bits/8.0;
    cout << "proof size: " << proofs_size_bytes/(1024.0*1024.0) << " MB\n";


    // verifier's action
    start = clock_start();
    
    vector<zz_pE*> mackey_mat0[dimension], mackey_mat1[dimension], mackey_vec0, mackey_vec1;
    ZKP->verifymsg_Auth(NumFields-1, proofs_delta_vec0, mackey_vec0);
    ZKP->verifymsg_Auth(NumFields-1, proofs_delta_vec1, mackey_vec1);
    for(int i = 0; i < dimension; ++i){
        ZKP->verifymsg_Auth(NumFields-1, proofs_delta_mat0[i], mackey_mat0[i]);
        ZKP->verifymsg_Auth(NumFields-1, proofs_delta_mat1[i], mackey_mat1[i]);
    }

    vproofs vpi;
    vpi.NumFields = NumFields;
    vpi.init();

    vector<zz_pE*> mackey_z0, mackey_z1;
    vector<zz_pE*> mackey_temp0, mackey_temp1;
    for(int i = 0; i < dimension; ++i){
        // "ckks.rotate"
        if(i != 0){
            ZKP->verifymsg_ciphertext_rotate(NumFields-1, mackey_vec0, mackey_vec1, num, prg_seed, length_seed, context, parms, gal_keys, proofs_rotate[i], proofs_mod, vpi,  mackey_vec0, mackey_vec1);
        }
        
        // "ckks.mult"
        vector<zz_pE*> mackey_d0, mackey_d1, mackey_d2;
        ZKP->verifymsg_ciphertext_mult(NumFields-1, mackey_mat0[i], mackey_mat1[i], mackey_vec0, mackey_vec1, 
                prg_seed, length_seed, proofs_mult[i], vpi, mackey_d0, mackey_d1, mackey_d2);
        
        // "ckks.relin"
        if(i == 0){
            ZKP->verifymsg_ciphertext_relin(NumFields-1, mackey_d0, mackey_d1, mackey_d2, prg_seed, length_seed, context, parms, rlk, proofs_relin[i], proofs_mod, vpi,
                mackey_z0, mackey_z1);
        }
        else{
            ZKP->verifymsg_ciphertext_relin(NumFields-1, mackey_d0, mackey_d1, mackey_d2, prg_seed, length_seed, context, parms, rlk, proofs_relin[i], proofs_mod, vpi,
                mackey_temp0, mackey_temp1);
        }
         
        // "ckks.add"
        if(i != 0){
            ZKP->verifymsg_ciphertext_add_inline(NumFields-1, mackey_temp0, mackey_temp1, mackey_z0, mackey_z1);
        }
    }

    ZKP->check_merged_proof(vpi, pi);

    double verify_time = time_from(start);
    verify_time += fs_time;
    cout << "verify time: " << verify_time/(1000.0) << " ms\n";

    if(!ZKP->check_computed_results(NumFields-1, ans_encrypted.data(0), z0_auth))
        cout << "z0 is not correct\n";
    if(!ZKP->check_computed_results(NumFields-1, ans_encrypted.data(1), z1_auth))
        cout << "z1 is not correct\n";
    
    for(int i = 0; i < NumFields-1; ++i){
        int pos = i+1;
        if(!ZKP->check_sVOLE(pos, z0_auth[i], mactag_z0[i], mackey_z0[i], N))
            cout << "VOLE for z0 is not correct\n";
        if(!ZKP->check_sVOLE(pos, z1_auth[i], mactag_z1[i], mackey_z1[i], N))
            cout << "VOLE for z1 is not correct\n";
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



void Basic_NN_Layers_Test(int NumInputs = 5){
    // set basic parameters for CKKS
    EncryptionParameters parms(scheme_type::ckks);
    size_t poly_modulus_degree = 4096;
    parms.set_poly_modulus_degree(poly_modulus_degree);
    parms.set_coeff_modulus(CoeffModulus::Create(poly_modulus_degree, { 37, 35, 37 }));
    SEALContext context(parms);
    auto& primefields = parms.coeff_modulus();
    double scale = pow(2.0, 11);

    // set zkp parameters
    int N = static_cast<int>(poly_modulus_degree);
    int NumFields = 3;
    long * PrimeFields = new long[NumFields];
    long * omega = new long[NumFields];
    int degree[3] = {4,4,4}; 
    // This is for NumInputs = 5
    int num_rvole[3] = {118788, 348164, 249860};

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
    Encryptor encryptor(context, public_key);
    Evaluator evaluator(context);
    Decryptor decryptor(context, secret_key);

    CKKSEncoder encoder(context);
    size_t slot_count = encoder.slot_count();
    cout << "Number of slots: " << slot_count << endl;
    
    // generate input vectors for plaintext
    vector<vector<double>> inputs;
    double curr_point = 1.0;
    vector<double> all_one;
    all_one.reserve(slot_count);
    for(int i = 0; i < slot_count; ++i){
        all_one.push_back(curr_point);
    }
    for(int i = 0; i < NumInputs; ++i){
        inputs.push_back(all_one);
    }
    vector<Plaintext> inputs_plain;
    vector<Ciphertext> inputs_encrypted;
    inputs_plain.resize(NumInputs);
    inputs_encrypted.resize(NumInputs);
    for(int i = 0; i < NumInputs; ++i){
        encoder.encode(inputs[i], scale, inputs_plain[i]);
        encryptor.encrypt(inputs_plain[i], inputs_encrypted[i]);
    }
    // generate some coeffcients for input layers
    vector<vector<double>> input_scalars;
    vector<double> input_shift;
    input_shift.reserve(slot_count);
    curr_point = 0.1;
    for (size_t i = 0; i < slot_count; i++)
    {
        all_one[i] = 0.1;
        input_shift.push_back(1.0 - 0.1*NumInputs);
    }
    
    for(int i = 0; i < NumInputs; ++i)
        input_scalars.push_back(all_one);
    
    vector<Plaintext> input_scalars_plain;
    input_scalars_plain.resize(NumInputs);
    Plaintext input_shift_plain;
    
    for(int i = 0; i < NumInputs; ++i){
        encoder.encode(input_scalars[i], scale, input_scalars_plain[i]);
    }
    encoder.encode(input_shift, scale*scale, input_shift_plain);

    // output of first layer (input layer)
    vector<Ciphertext> output_firstlayer;
    output_firstlayer.resize(3);

    
    auto cipher_start = clock_start();
    for(int i = 0; i < 3; ++i){
        vector<Ciphertext> temp_cipher;
        temp_cipher.resize(NumInputs);
        for(int j = 0; j < NumInputs; ++j){
            evaluator.multiply_plain(inputs_encrypted[j], input_scalars_plain[j], temp_cipher[j]);
        }
        evaluator.add(temp_cipher[0], temp_cipher[1], output_firstlayer[i]);
        for(int j = 2; j < NumInputs; ++j){
            evaluator.add_inplace(output_firstlayer[i], temp_cipher[j]);
        }
        evaluator.add_plain_inplace(output_firstlayer[i], input_shift_plain);
    }

    for(int i = 0; i < 3; ++i){
        evaluator.square_inplace(output_firstlayer[i]);
        evaluator.relinearize_inplace(output_firstlayer[i], relin_keys);
        evaluator.rescale_to_next_inplace(output_firstlayer[i]);
    }

    double seal_time = time_from(cipher_start);

    // generate the coefficients for the second layer
    double scale2 = scale*scale*scale*scale/PrimeFields[NumFields-1];
    for (size_t i = 0; i < slot_count; i++)
    {
        input_shift[i] = 1.0 - 0.1*3;
    }
    vector<Plaintext> second_scalars_plain;
    second_scalars_plain.resize(3);
    Plaintext second_shift_plain;
    auto paraid = output_firstlayer[0].parms_id();
    for(int i = 0; i < 3; ++i){
        encoder.encode(input_scalars[i], paraid, scale2, second_scalars_plain[i]);
    }

    encoder.encode(input_shift, paraid, scale2*scale2, second_shift_plain);

    // output of the second layer
    Ciphertext output_secondlayer;

    cipher_start = clock_start();
    vector<Ciphertext> temp_cipher;
    temp_cipher.resize(3);
    for(int i = 0; i < 3; ++i){
        evaluator.multiply_plain(output_firstlayer[i], second_scalars_plain[i], temp_cipher[i]);
    }
    evaluator.add(temp_cipher[0], temp_cipher[1], output_secondlayer);
    evaluator.add_inplace(output_secondlayer, temp_cipher[2]);
    evaluator.add_plain_inplace(output_secondlayer, second_shift_plain);
    evaluator.square_inplace(output_secondlayer);
    evaluator.relinearize_inplace(output_secondlayer, relin_keys);

    seal_time += time_from(cipher_start);

    cout << "========================= Performance ========================\n";
    cout << "HE time: " << seal_time/1000.0 << " ms\n";

    volezk * ZKP = new volezk(N, NumFields, PrimeFields, omega, degree);

    vector<int> posindex = {0,1,2,2,1,1,0,1,2,2,1,1,0,1,2,2,1,1,0,1,1};
    int num_mods = posindex.size();
    vector<vector<int>> fieldindex = {{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2},{1,2},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2},{1,2},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2},{1,2},{1,0},{1,0},{1,0}};
    vector<int> num_fields;
    for(int i = 0; i < fieldindex.size(); ++i){
        num_fields.emplace_back(fieldindex[i].size());
    }

    auto start = clock_start();
    ZKP->trusted_dealer_for_rvole(num_rvole,3022976);
    ZKP->preprocessing_other_than_rvole(); 
    ZKP->trusted_dealer_for_EQTMOD(num_mods, posindex, fieldindex, num_fields);
    double prep_time = time_from(start);
    cout << "Prep time: " << prep_time/1000.0 << " ms\n";


    // get values of ciphertexts/plaintexts
    vector<uint64_t*> input_a, input_cipher0, input_cipher1, second_a;
    input_a.resize(NumInputs);
    input_cipher0.resize(NumInputs);
    input_cipher1.resize(NumInputs);
    for(int i = 0; i < NumInputs; ++i){
        input_a[i] = input_scalars_plain[i].data();
        input_cipher0[i] = inputs_encrypted[i].data(0);
        input_cipher1[i] = inputs_encrypted[i].data(1);
    }
    auto input_b = input_shift_plain.data();
    second_a.resize(3);
    for(int i = 0; i < 3; ++i){
        second_a[i] = second_scalars_plain[i].data();
    }
    auto second_b = second_shift_plain.data();


     // prover's action
    start = clock_start();
    vec_vec_zz_p proofs_delta_input_cipher0[NumInputs], proofs_delta_input_cipher1[NumInputs];

    // authenticate inputs, get [input_cipher0], [input_cipher1]
    vec_vec_zz_p input_cipher0_auth[NumInputs], input_cipher1_auth[NumInputs];
    vector<zz_pE*> mactag_input_cipher0[NumInputs], mactag_input_cipher1[NumInputs];
    for(int i = 0; i < NumInputs; ++i){
        ZKP->provemsg_Auth(NumFields-1, input_cipher0[i], proofs_delta_input_cipher0[i], input_cipher0_auth[i], mactag_input_cipher0[i]);
        ZKP->provemsg_Auth(NumFields-1, input_cipher1[i], proofs_delta_input_cipher1[i], input_cipher1_auth[i], mactag_input_cipher1[i]);
    }

    // Fiat-Shamir
    int data_for_hash_size = 2*NumInputs*(NumFields-1)*N;
    long data_for_hash[data_for_hash_size];
    for(int i = 0; i < NumFields-1; ++i){
        ZKP->SwitchMod(i+1);
        for(int j = 0; j < N; ++j){
            for(int k = 0; k < NumInputs; ++k){
                data_for_hash[2*k*(NumFields-1)*N + i*N+j] = proofs_delta_input_cipher0[k][i][j]._zz_p__rep;
                data_for_hash[(2*k+1)*(NumFields-1)*N + i*N+j] = proofs_delta_input_cipher1[k][i][j]._zz_p__rep;
            }
        }
    }
    unsigned char prg_seed[32];
    int length_seed = 32; 
    Hash::hash_once(prg_seed, data_for_hash, sizeof(data_for_hash));

    // prove the first layer
    vec_vec_zz_p temp_cipher0[NumInputs], temp_cipher1[NumInputs];
    vector<zz_pE*> mactag_temp_cipher0[NumInputs], mactag_temp_cipher1[NumInputs];
    for(int i = 0; i < NumInputs; ++i){
        temp_cipher0[i].SetLength(NumFields-1);
        temp_cipher1[i].SetLength(NumFields-1);
        mactag_temp_cipher0[i].resize(NumFields-1);
        mactag_temp_cipher1[i].resize(NumFields-1);
        for(int j = 0; j < NumFields-1; ++j){
            temp_cipher0[i][j].SetLength(N);
            temp_cipher1[i][j].SetLength(N);
            mactag_temp_cipher0[i][j] = new zz_pE[N];
            mactag_temp_cipher1[i][j] = new zz_pE[N];
        }
    }
    vec_vec_zz_p output0_first[3], output1_first[3];
    vector<zz_pE*> mactag_output0_first[3], mactag_output1_first[3];
    for(int i = 0; i < 3; ++i){
        output0_first[i].SetLength(NumFields-1);
        output1_first[i].SetLength(NumFields-1);
        mactag_output0_first[i].resize(NumFields-1);
        mactag_output1_first[i].resize(NumFields-1);
        for(int j = 0; j < NumFields-1; ++j){
            output0_first[i][j].SetLength(N);
            output1_first[i][j].SetLength(N);
            mactag_output0_first[i][j] = new zz_pE[N];
            mactag_output1_first[i][j] = new zz_pE[N];
        }
    }
    
    for(int i = 0; i < 3; ++i){
        for(int j = 0; j < NumInputs; ++j){
            ZKP->provemsg_ciphertext_mult_plain(NumFields-1, input_cipher0_auth[j], input_cipher1_auth[j], mactag_input_cipher0[j], mactag_input_cipher1[j], input_a[j], temp_cipher0[j], temp_cipher1[j], mactag_temp_cipher0[j], mactag_temp_cipher1[j]);
        }
        ZKP->provemsg_ciphertext_add(NumFields-1, temp_cipher0[0], temp_cipher1[0], mactag_temp_cipher0[0], mactag_temp_cipher1[0], temp_cipher0[1], temp_cipher1[1], mactag_temp_cipher0[1], mactag_temp_cipher1[1], 
                                    output0_first[i], output1_first[i], mactag_output0_first[i], mactag_output1_first[i]);
        for(int j = 2; j < NumInputs; ++j){
            ZKP->provemsg_ciphertext_add_inline(NumFields-1, temp_cipher0[j], temp_cipher1[j], mactag_temp_cipher0[j], mactag_temp_cipher1[j], output0_first[i], output1_first[i], mactag_output0_first[i], mactag_output1_first[i]);
        }
        ZKP->provemsg_ciphertext_add_plain_inline(NumFields-1, input_b, output0_first[i]);
    }

    // prepare "ckks.square"
    vec_vec_zz_p d0_auth, d1_auth, d2_auth;
    vector<zz_pE*> mactag_d0_ptr, mactag_d1_ptr, mactag_d2_ptr;
    proofs pi;
    pi.NumFields = NumFields;
    pi.init();
    auxproofs_mult proofs_mult_firstlayer[3];
    // prepare "ckks.relin"
    vec_vec_zz_p z0_auth, z1_auth;
    vector<zz_pE*> mactag_z0, mactag_z1;
    auxproofs_ks proofs_ks_firstlayer[3];
    for(int i = 0; i < 3; ++i){
        proofs_ks_firstlayer[i].m = NumFields-1;
        proofs_ks_firstlayer[i].init();
    }
    auto rlk = relin_keys.key(2);
    // prepare "ckks.ms"
    auxproofs_ms proofs_ms_firstlayer[3];
    vector<auxproofs_mod> proofs_mod(num_mods);

    int* modswitchfield = new int[NumFields-1];
    for(int i = 0; i < NumFields-1; ++i)
        modswitchfield[i] = i+1;
    for(int i = 0; i < 3; ++i){
        // prove "ckks.square"
        ZKP->provemsg_ciphertext_mult(NumFields-1, output0_first[i], output1_first[i], output0_first[i], output1_first[i], mactag_output0_first[i], mactag_output1_first[i], mactag_output0_first[i], mactag_output1_first[i], prg_seed, length_seed, 
            proofs_mult_firstlayer[i],  pi, d0_auth, d1_auth, d2_auth, mactag_d0_ptr, mactag_d1_ptr, mactag_d2_ptr);
        // prove "ckks.relin"
        ZKP->provemsg_ciphertext_relin(NumFields-1, d0_auth, d1_auth, d2_auth, mactag_d0_ptr, mactag_d1_ptr, mactag_d2_ptr, prg_seed, length_seed, context, parms, rlk, proofs_ks_firstlayer[i],proofs_mod, pi,
            z0_auth, z1_auth, mactag_z0, mactag_z1);
        // prove "ckks.ms"
        ZKP->provemsg_ciphertext_modswitch(modswitchfield, NumFields-1, z0_auth, z1_auth, mactag_z0, mactag_z1,  context, parms, prg_seed, length_seed, proofs_ms_firstlayer[i], proofs_mod, pi,
										output0_first[i], output1_first[i], mactag_output0_first[i], mactag_output1_first[i]);
    }

    // prove the second layer
    vec_vec_zz_p output0_second, output1_second;
    vector<zz_pE*> mactag_output0_second, mactag_output1_second;
    output0_second.SetLength(NumFields-2);
    output1_second.SetLength(NumFields-2);
    mactag_output0_second.resize(NumFields-2);
    mactag_output1_second.resize(NumFields-2);
    for(int i = 0; i < NumFields-2; ++i){
        output0_second[i].SetLength(N);
        output1_second[i].SetLength(N);
        mactag_output0_second[i] = new zz_pE[N];
        mactag_output1_second[i] = new zz_pE[N];
    }
    for(int i = 0; i < 3; ++i){
        ZKP->provemsg_ciphertext_mult_plain(NumFields-2, output0_first[i], output1_first[i], mactag_output0_first[i], mactag_output1_first[i], second_a[i], temp_cipher0[i], temp_cipher1[i], mactag_temp_cipher0[i],mactag_temp_cipher1[i]);
    }
    ZKP->provemsg_ciphertext_add(NumFields-2, temp_cipher0[0], temp_cipher1[0], mactag_temp_cipher0[0], mactag_temp_cipher1[0], temp_cipher0[1], temp_cipher1[1], mactag_temp_cipher0[1], mactag_temp_cipher1[1],
                                output0_second, output1_second, mactag_output0_second, mactag_output1_second);
    ZKP->provemsg_ciphertext_add_inline(NumFields-2, temp_cipher0[2],temp_cipher1[2], mactag_temp_cipher0[2], mactag_temp_cipher1[2], output0_second, output1_second, mactag_output0_second, mactag_output1_second);
    ZKP->provemsg_ciphertext_add_plain_inline(NumFields-2, second_b, output0_second);

    // prove "ckks.square"
    vec_vec_zz_p d0_second, d1_second, d2_second;
    vector<zz_pE*> mactag_d0_second, mactag_d1_second, mactag_d2_second;
    auxproofs_mult proofs_mult_secondlayer;
    ZKP->provemsg_ciphertext_mult(NumFields-2, output0_second, output1_second, output0_second, output1_second, mactag_output0_second, mactag_output1_second, mactag_output0_second, mactag_output1_second, prg_seed, length_seed, 
            proofs_mult_secondlayer, pi, d0_second, d1_second, d2_second, mactag_d0_second, mactag_d1_second, mactag_d2_second);

    // prove "ckks.relin"
    vec_vec_zz_p output0_final, output1_final;
    vector<zz_pE*> mactag_output0_final, mactag_output1_final;
    auxproofs_ks proofs_ks_secondlayer;
    proofs_ks_secondlayer.m = NumFields-2;
    proofs_ks_secondlayer.init();
    ZKP->provemsg_ciphertext_relin(NumFields-2, d0_second, d1_second, d2_second, mactag_d0_second, mactag_d1_second, mactag_d2_second, prg_seed, length_seed, context, parms, rlk, proofs_ks_secondlayer, proofs_mod, pi,
        output0_final, output1_final, mactag_output0_final, mactag_output1_final);

    // merge  proofs
    ZKP->merge_proofs(pi);
    
    double prover_time = time_from(start);
    cout << "prover time: " << prover_time/1000.0 << " ms\n";

    // calculate the proof size
    // authenticate input
    long proofs_size_bits = 2*NumInputs*(NumFields-1)*N*sizeof(long)*8;
    // multiplication proofs
    for(int i = 0; i < 3; ++i){ // first layer
        proofs_size_bits += proofs_mult_firstlayer[i].bits();
    }
    proofs_size_bits += proofs_mult_secondlayer.bits();
    // relin and mod-switching proofs
    for(int i = 0; i < 3; ++i){
        proofs_size_bits += proofs_ks_firstlayer[i].bits();
        proofs_size_bits += proofs_ms_firstlayer[i].bits();
    }
    proofs_size_bits += proofs_ks_secondlayer.bits();
    proofs_size_bits += pi.bits();
    proofs_size_bits += pi.bits();
    for(int j = 0; j < ZKP->consumed_point_mod_prove; ++j){
        proofs_size_bits += proofs_mod[j].bits();
    }

    double proofs_size_bytes = proofs_size_bits/8.0;
    cout << "proof size: " << proofs_size_bytes/(1024.0*1024.0) << " Mbytes\n";

    // verifier's action
    start = clock_start();
    vector<zz_pE*> mackey_input_cipher0[NumInputs], mackey_input_cipher1[NumInputs];
    for(int i = 0; i < NumInputs; ++i){
        ZKP->verifymsg_Auth(NumFields-1, proofs_delta_input_cipher0[i], mackey_input_cipher0[i]);
        ZKP->verifymsg_Auth(NumFields-1, proofs_delta_input_cipher1[i], mackey_input_cipher1[i]);
    }

    // Fiat-Shamir
    int vdata_for_hash_size = 2*NumInputs*(NumFields-1)*N;
    long vdata_for_hash[data_for_hash_size];
    for(int i = 0; i < NumFields-1; ++i){
        ZKP->SwitchMod(i+1);
        for(int j = 0; j < N; ++j){
            for(int k = 0; k < NumInputs; ++k){
                vdata_for_hash[2*k*(NumFields-1)*N + i*N+j] = proofs_delta_input_cipher0[k][i][j]._zz_p__rep;
                vdata_for_hash[(2*k+1)*(NumFields-1)*N + i*N+j] = proofs_delta_input_cipher1[k][i][j]._zz_p__rep;
            }
        }
    }
    unsigned char vprg_seed[32];
    int vlength_seed = 32; 
    Hash::hash_once(vprg_seed, vdata_for_hash, sizeof(vdata_for_hash));

    // verify the first layer
    vector<zz_pE*> mackey_temp_cipher0[NumInputs],mackey_temp_cipher1[NumInputs];
    for(int i = 0; i < NumInputs; ++i){
        mackey_temp_cipher0[i].resize(NumFields-1);
        mackey_temp_cipher1[i].resize(NumFields-1);
        for(int j = 0; j < NumFields-1; ++j){
            mackey_temp_cipher0[i][j] = new zz_pE[N];
            mackey_temp_cipher1[i][j] = new zz_pE[N];
        }
    }
    vector<zz_pE*> mackey_output0_first[3], mackey_output1_first[3];
    for(int i = 0; i < 3; ++i){
        mackey_output0_first[i].resize(NumFields-1);
        mackey_output1_first[i].resize(NumFields-1);
        for(int j = 0; j < NumFields-1; ++j){
            mackey_output0_first[i][j] = new zz_pE[N];
            mackey_output1_first[i][j] = new zz_pE[N];
        }
    }
    for(int i = 0; i < 3; ++i){
        for(int j = 0; j < NumInputs; ++j){
            ZKP->verifymsg_ciphertext_mult_plain(NumFields-1, mackey_input_cipher0[j], mackey_input_cipher1[j], input_a[j], mackey_temp_cipher0[j], mackey_temp_cipher1[j]);
        }
        ZKP->verifymsg_ciphertext_add(NumFields-1, mackey_temp_cipher0[0], mackey_temp_cipher1[0], mackey_temp_cipher0[1], mackey_temp_cipher1[1], mackey_output0_first[i], mackey_output1_first[i]);
        for(int j = 2; j < NumInputs; ++j){
            ZKP->verifymsg_ciphertext_add_inline(NumFields-1, mackey_temp_cipher0[j], mackey_temp_cipher1[j], mackey_output0_first[i], mackey_output1_first[i]);
        }
        ZKP->verifymsg_ciphertext_add_plain_inline(NumFields-1, input_b, mackey_output0_first[i]);
    }

    // prepare "ckks.square"
    vector<zz_pE*> mackey_d0_ptr, mackey_d1_ptr, mackey_d2_ptr;
    vproofs vpi;
    vpi.NumFields = NumFields;
    vpi.init();
    // prepare "ckks.relin"
    vector<zz_pE*> mackey_z0, mackey_z1;
    for(int i = 0; i < 3; ++i){
        // verify "ckks.square"
        ZKP->verifymsg_ciphertext_mult(NumFields-1, mackey_output0_first[i], mackey_output1_first[i], mackey_output0_first[i], mackey_output1_first[i], prg_seed, length_seed, proofs_mult_firstlayer[i], vpi, 
                    mackey_d0_ptr, mackey_d1_ptr, mackey_d2_ptr);
        // verify "ckks.relin"
        ZKP->verifymsg_ciphertext_relin(NumFields-1, mackey_d0_ptr, mackey_d1_ptr, mackey_d2_ptr, vprg_seed, vlength_seed, context, parms, rlk, proofs_ks_firstlayer[i], proofs_mod, vpi, mackey_z0, mackey_z1);
        // verify "ckks.ms"
        ZKP->verifymsg_ciphertext_modswitch(modswitchfield, NumFields-1, mackey_z0, mackey_z1,  context, parms, vprg_seed, vlength_seed, proofs_ms_firstlayer[i],proofs_mod, vpi,
										mackey_output0_first[i], mackey_output1_first[i]);
    }

    // verify the second layer
    vector<zz_pE*> mackey_output0_second, mackey_output1_second;
    mackey_output0_second.resize(NumFields-2);
    mackey_output1_second.resize(NumFields-2);
    for(int i = 0; i < NumFields-2; ++i){
        mackey_output0_second[i] = new zz_pE[N];
        mackey_output1_second[i] = new zz_pE[N];
    }
    for(int i = 0; i < 3; ++i){
        ZKP->verifymsg_ciphertext_mult_plain(NumFields-2, mackey_output0_first[i], mackey_output1_first[i], second_a[i], mackey_temp_cipher0[i], mackey_temp_cipher1[i]);
    }
    ZKP->verifymsg_ciphertext_add(NumFields-2, mackey_temp_cipher0[0], mackey_temp_cipher1[0], mackey_temp_cipher0[1], mackey_temp_cipher1[1], mackey_output0_second, mackey_output1_second);
    ZKP->verifymsg_ciphertext_add_inline(NumFields-2, mackey_temp_cipher0[2], mackey_temp_cipher1[2], mackey_output0_second, mackey_output1_second);
    ZKP->verifymsg_ciphertext_add_plain_inline(NumFields-2, second_b, mackey_output0_second);

    // verify "ckks.square"
    vector<zz_pE*> mackey_d0_second, mackey_d1_second, mackey_d2_second;
    ZKP->verifymsg_ciphertext_mult(NumFields-2, mackey_output0_second, mackey_output1_second, mackey_output0_second, mackey_output1_second, vprg_seed, vlength_seed, proofs_mult_secondlayer, vpi, 
                    mackey_d0_second, mackey_d1_second, mackey_d2_second);
    // verify "ckks.relin"
    vector<zz_pE*> mackey_output0_final, mackey_output1_final;
    ZKP->verifymsg_ciphertext_relin(NumFields-2, mackey_d0_second, mackey_d1_second, mackey_d2_second, vprg_seed, vlength_seed, context, parms, rlk, proofs_ks_secondlayer, proofs_mod, vpi, mackey_output0_final, mackey_output1_final);
   

    // check multiplication proofs
    ZKP->check_merged_proof(vpi, pi);

    double verifier_time = time_from(start);
    cout << "verifier time: " << verifier_time/1000.0 << " ms\n";

    // check the validity of output0_second, output0_second
    auto seal_output0 = output_secondlayer.data(0);
    auto seal_output1 = output_secondlayer.data(1);
    if(!ZKP->check_computed_results(NumFields-2, seal_output0, output0_final))
        cout << "output0_final is not correctly computed!\n";
    if(!ZKP->check_computed_results(NumFields-2, seal_output1, output1_final))
        cout << "output1_final is not correctly computed!\n";
    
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



