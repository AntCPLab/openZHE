#pragma once

#include "volezk.h"

using namespace std;
using namespace emp;
using namespace NTL;
using namespace seal;

void AdderCir_Test(){
    // set basic parameters for CKKS
    EncryptionParameters parms(scheme_type::ckks);
    size_t poly_modulus_degree = 8192;
    parms.set_poly_modulus_degree(poly_modulus_degree);
    parms.set_coeff_modulus(CoeffModulus::Create(poly_modulus_degree, { 58,44,44,58}));
    SEALContext context(parms);
    auto& primefields = parms.coeff_modulus();

    // set zkp parameters
    int N = static_cast<int>(poly_modulus_degree);
    int NumFields = 4;
    long * PrimeFields = new long[NumFields];
    long * omega = new long[NumFields];
    int degree[4] = {3, 3, 3, 3}; 
    int num_rvole[4] = {1064963, 1884163, 1884163,1884163};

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


    volezk * ZKP = new volezk(N, NumFields, PrimeFields, omega, degree);
    
    ZKP->trusted_dealer_for_rvole(num_rvole); 

   
    auto start = clock_start();
    ZKP->preprocessing_other_than_rvole(); 
    int num_mods = 1;
    vector<int> posindex = {0};
    vector<vector<int>> fieldindex = {{1,2,3,0}};
    vector<int> num_fields = {4};
    ZKP->trusted_dealer_for_EQTMOD(num_mods, posindex, fieldindex, num_fields);
    double prep_time = time_from(start);
    cout << "Prep time (excluding rvole generation time): " << prep_time/1000.0 << " ms\n";

    // test the random VOLE over F2
    for(int i = 0; i < ZKP->NumRVOLE_binary; ++i){
        block temp = ZKP->MacKey_RVOLE_binary[i];

        if(ZKP->value_RVOLE_binary[i]){
            temp = temp ^ ZKP->Delta_binary;
        }

        if(!cmpBlock(&temp, &ZKP->MacTag_RVOLE_binary[i], 1)){
            cout << "random VOLE over F2 fails!" << endl;
            return;
        }
    }

    //test the random VOLE over F2^lambda
    block temp_block;
    gfmul(ZKP->value_mask_binary[0], ZKP->Delta_binary, &temp_block);
    temp_block = temp_block ^ ZKP->MacKey_mask_binary[0];
    if(!cmpBlock(&temp_block, &ZKP->MacTag_mask_binary[0], 1)){
        cout << "random VOLE over F2^lambda fails!" << endl;
        return;
    }

    cout << "Test for random VOLE passes!" << endl;

    int length = 5;
    PRG prg;
    block prgseed = zero_block;
    vector<bool> in_priv(length),in_pub(length), mask_andgates;
    vector<block> mactag_in_priv(length), mackey_in_priv(length), proofs_andgates(2);
    cout << "in_priv: ";
    for(int i = 0; i < length; ++i){
        cout << ZKP->value_RVOLE_binary[i+ZKP->RVOLEconsumed_binary_prove];
        in_priv[i] = ZKP->value_RVOLE_binary[i+ZKP->RVOLEconsumed_binary_prove];
        mactag_in_priv[i] = ZKP->MacTag_RVOLE_binary[i+ZKP->RVOLEconsumed_binary_prove];
        mackey_in_priv[i] = ZKP->MacKey_RVOLE_binary[i+ZKP->RVOLEconsumed_binary_verify];
    }
    cout << endl;

    cout << "in_pub: ";
    for(int i = 0; i < length; ++i){
        in_pub[i] = 1;
        cout << in_pub[i];
    }
    cout << endl;

    prg.reseed(&prgseed);
    proofs_andgates[0] = proofs_andgates[1] = zero_block;
    bool out;
    block mactag_output, mackey_output;
    ZKP->provemsg_AdderCirc(length, prg, in_priv, mactag_in_priv, in_pub, out, mactag_output, mask_andgates, proofs_andgates);

    block vproof_andgates = zero_block;
    prg.reseed(&prgseed);
    ZKP->verifymsg_AdderCirc(length, prg, mackey_in_priv, in_pub, mackey_output, mask_andgates, vproof_andgates);

    cout << "out: ";
    cout << out;
    cout << endl;


    block mul_value, mul_mactag, mul_mackey;
    mul_value = proofs_andgates[1] ^ ZKP->value_mask_binary[0];
    gfmul(mul_value, ZKP->Delta_binary, &temp_block);
    mul_mackey = ZKP->MacKey_mask_binary[0] ^ vproof_andgates;
    mul_mactag = ZKP->MacTag_mask_binary[0] ^ proofs_andgates[0];
    temp_block = temp_block ^ mul_mackey;
    if(!cmpBlock(&temp_block, &mul_mactag, 1)){
        cout << "The multiplication check cannot be passed!\n";
        return;
    }

    cout << endl;
}

void Mod_Test(){
    // set basic parameters for CKKS
    EncryptionParameters parms(scheme_type::ckks);
    size_t poly_modulus_degree = 8192;
    parms.set_poly_modulus_degree(poly_modulus_degree);
    parms.set_coeff_modulus(CoeffModulus::Create(poly_modulus_degree, { 58,44,44,58}));
    SEALContext context(parms);
    auto& primefields = parms.coeff_modulus();

    // set zkp parameters
    int N = static_cast<int>(poly_modulus_degree);
    int NumFields = 4;
    long * PrimeFields = new long[NumFields];
    long * omega = new long[NumFields];
    int degree[4] = {3, 3, 3, 3}; 
    int num_rvole[4] = {1064963, 1884163, 1884163,1884163};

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


    volezk * ZKP = new volezk(N, NumFields, PrimeFields, omega, degree);
    
    ZKP->trusted_dealer_for_rvole(num_rvole); 

    auto start = clock_start();
    ZKP->preprocessing_other_than_rvole(); 
    int num_mods = 1;
    vector<int> posindex = {0};
    vector<vector<int>> fieldindex = {{1,2,3,0}};
    vector<int> num_fields = {4};
    ZKP->trusted_dealer_for_EQTMOD(num_mods, posindex, fieldindex, num_fields);
    double prep_time = time_from(start);
    cout << "Prep time (excluding rvole generation time): " << prep_time/1000.0 << " ms\n";

    
    unsigned char prg_seed[32];
    int length_seed = 32; 


    // test for the preprocessing values that will be used in EQTMOD
    for(int i = 0; i < num_mods; ++i){
        int pos = fieldindex[i][posindex[i]];

        ZKP->SwitchMod(pos);
        vector<long> t_pos(ZKP->N);
        for(int j = 0; j < ZKP->N; ++j){
            t_pos[j] = ZKP->tuples[i].t[pos][j].LoopHole();

            // check if the bit-decomposition of t_pos is correct
            long temp_value = 0;          
            for(int k = 0; k < ZKP->tuples[i].bits_t_pos[j].size(); ++k){
                if(ZKP->tuples[i].bits_t_pos[j][k]){
                    long offset = 1L << k;
                    temp_value += offset;
                }
            }
            if(t_pos[j] != temp_value){
                cout << "The generated bits_t_pos is wrong!\n";
                return;
            }

        }
        
        // check if t_i = t_pos mod Field[i]
        for(int j = 0; j < num_fields[i]; ++j){
            if(j == posindex[i])
                continue;
            int curpos = fieldindex[i][j];
            ZKP->SwitchMod(curpos);
            zz_p temp_value;
            for(int k = 0; k < ZKP->N; ++k){
                conv(temp_value, t_pos[k]);
                if(temp_value != ZKP->tuples[i].t[curpos][k]){
                    cout << "The generated t is wrong!\n";
                    return;
                }
            }
        }

        
        // check if r and s are correct
         for(int j = 0; j < num_fields[i]; ++j){
            if(j == posindex[i])
                continue;
            int curpos = fieldindex[i][j];
            ZKP->SwitchMod(curpos);
            for(int k = 0; k < ZKP->N; ++k){
                long temp_value = 0;
                if(ZKP->tuples[i].r_bool[k]){
                    temp_value = 1;
                }
                
                if(ZKP->tuples[i].r_arith[curpos][k].LoopHole() != temp_value){
                    cout << "The generated r_arith is wrong!\n";
                    return;
                }

                zz_p temp_p;
                mul(temp_p, 1-2*ZKP->tuples[i].r_arith[curpos][k],ZKP->tuples[i].s[curpos][k]);
                if(temp_p.LoopHole() != 1L){
                    cout << "The generated s is wrong!\n";
                    return;
                }
            }
        }

        // check the VOLE of the preprocessing values
        for(int j = 0; j < num_fields[i]; ++j){
            int curpos = fieldindex[i][j];
            ZKP->SwitchMod(curpos);

            for(int k = 0; k < ZKP->N; ++k){
                zz_pE temp_pe;
                mul(temp_pe, ZKP->tuples[i].t[curpos][k], ZKP->Delta[curpos]);
                sub(temp_pe, ZKP->tuples[i].mackey_t[curpos][k], temp_pe);
                if(temp_pe != ZKP->tuples[i].mactag_t[curpos][k]){
                    cout << "The generated VOLE of t is wrong!\n";
                    return;
                }
            }

            if(curpos == pos){
                continue;
            }

            for(int k = 0; k < ZKP->N; ++k){
                zz_pE temp_pe;
                mul(temp_pe, ZKP->tuples[i].r_arith[curpos][k], ZKP->Delta[curpos]);
                sub(temp_pe, ZKP->tuples[i].mackey_r_arith[curpos][k], temp_pe);
                if(temp_pe != ZKP->tuples[i].mactag_r_arith[curpos][k]){
                    cout << "The generated VOLE of r_arith is wrong!\n";
                    return;
                }

                mul(temp_pe, ZKP->tuples[i].s[curpos][k], ZKP->Delta[curpos]);
                sub(temp_pe, ZKP->tuples[i].mackey_s[curpos][k], temp_pe);
                if(temp_pe != ZKP->tuples[i].mactag_s[curpos][k]){
                    cout << "The generated VOLE of s is wrong!\n";
                    return;
                }
            }
        }

        for(int j = 0; j < ZKP->N; ++j){
            block temp_block = ZKP->tuples[i].mackey_r_bool[j];
            if(ZKP->tuples[i].r_bool[j]){
                temp_block = temp_block ^ ZKP->Delta_binary;
            }
            if(!cmpBlock(&temp_block, &ZKP->tuples[i].mactag_r_bool[j], 1)){
                cout << "The generated VOLE of r_bool is wrong!\n";
                return;
            }

            for(int k = 0; k < ZKP->tuples[i].bits_t_pos[j].size(); ++k){
                temp_block = ZKP->tuples[i].mackey_bits_t_pos[j][k];
                if(ZKP->tuples[i].bits_t_pos[j][k]){
                    temp_block = temp_block ^ ZKP->Delta_binary;
                }
                if(!cmpBlock(&temp_block, &ZKP->tuples[i].mactag_bits_t_pos[j][k], 1)){
                    cout << "The generated VOLE of bits_t_pos is wrong!\n";
                    cout <<"j: " << j << "; k: " << k<<endl;
                    return;
                }
            }
        }

    }

    cout << "Test for preprocessing passes!\n";

    // test for EQTMOD
    auxproofs_mod aux_mod[num_mods];
    proofs pi;
    pi.NumFields = NumFields;
    pi.init();
    vproofs vpi;
    vpi.NumFields = NumFields;
    vpi.init();
    vec_vec_zz_p proofs_delta_u[num_mods];
    for(int i = 0; i < num_mods; ++i){
        vec_vec_zz_p u;
        u.SetLength(num_fields[i]);

        int cur_pos = fieldindex[i][posindex[i]];
        ZKP->SwitchMod(cur_pos);
        u[posindex[i]].SetLength(ZKP->N);
        random(u[posindex[i]], ZKP->N); // generete a random vector at index posindex[i] over Field[cur_pos]
        vector<long> value_u_pos(ZKP->N);
        for(int j = 0; j < ZKP->N; ++j){
            value_u_pos[j] = u[posindex[i]][j].LoopHole();
        }
        for(int j = 0; j < num_fields[i]; ++j){
            int pos = fieldindex[i][j];
            if(pos == cur_pos)
                continue;
            u[j].SetLength(ZKP->N);
            ZKP->SwitchMod(pos);
            for(int k = 0; k < ZKP->N; ++k){
                conv(u[j][k], value_u_pos[k]); // perform modular operation over other fields
            }
        }

        vector<zz_pE*> mactag_u;
        proofs_delta_u[i].SetLength(num_fields[i]);
        mactag_u.resize(num_fields[i]);
        for(int j = 0; j < num_fields[i]; ++j){
            ZKP->SwitchMod(fieldindex[i][j]);
 
            ZKP->provemsg_Auth(fieldindex[i][j], u[j], proofs_delta_u[i][j], mactag_u[j], ZKP->N);
        }

        int mod_fieldindex[num_fields[i]];
        for(int j = 0; j < num_fields[i]; ++j){
            mod_fieldindex[j] = fieldindex[i][j];
        }

        auto start = clock_start();
        ZKP->provemsg_EQT_MOD(mod_fieldindex, num_fields[i], posindex[i], u, mactag_u, ZKP->N, prg_seed, length_seed, aux_mod[i], pi);
        double time = time_from(start);
        cout << "EQT_MOD time: " << time/1000.0 <<"ms\n";
    }

    for(int i = 0; i < num_mods; ++i){
        int mod_fieldindex[num_fields[i]];
        for(int j = 0; j < num_fields[i]; ++j){
            mod_fieldindex[j] = fieldindex[i][j];
        }

        vector<zz_pE*> mackey_u;
        mackey_u.resize(num_fields[i]);
        for(int j = 0; j < num_fields[i]; ++j){
            ZKP->SwitchMod(fieldindex[i][j]);

            ZKP->verifymsg_Auth(fieldindex[i][j], proofs_delta_u[i][j], mackey_u[j], ZKP->N);
        }

        ZKP->verifymsg_EQT_MOD(mod_fieldindex, num_fields[i], posindex[i], mackey_u, ZKP->N, prg_seed, length_seed, aux_mod[i], vpi);
    }

    ZKP->merge_proofs(pi);
    ZKP->check_merged_proof(vpi, pi);
    
    cout << "Test for EQTMOD passes!\n";

}