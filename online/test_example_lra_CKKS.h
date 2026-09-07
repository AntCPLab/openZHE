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

        Implementation of Logistic Regression Approximation (LRA) 

	***********************************************************************/

template<typename T>
void print_vector(vector<T> vec, size_t print_size, int precision);

template <class Type>
Type string2Num(const string str);
void generateConstMatrix(CKKSEncoder & encoder, Plaintext & ret, parms_id_type paraid, int slot_count, int featureNum, double scale, double val);
void generateEncryptedBatch(ifstream& fin, CKKSEncoder& encoder, Encryptor& encryptor, double scale, double scale2, int featureNum, int batchSize, Ciphertext& encrypted_features, Ciphertext &encrypted_labels);


void lra_Test(const string filePath){
    //best feature number for packing:  2^n (including const feature)
	const int featureNum = 16;
	const double learnRate = 0.2;
	//const double momentum = 0.95;

    // set basic parameters for CKKS
    EncryptionParameters parms(scheme_type::ckks);
    size_t poly_modulus_degree = 16384;
    parms.set_poly_modulus_degree(poly_modulus_degree);
    parms.set_coeff_modulus(CoeffModulus::Create(poly_modulus_degree, {48, 48, 48, 48, 48, 48, 48, 48}));
    SEALContext context(parms);
    auto& primefields = parms.coeff_modulus();

    // set zkp parameters
    int N = static_cast<int>(poly_modulus_degree);
    int NumFields = 8;
    long * PrimeFields = new long[NumFields];
    long * omega = new long[NumFields];
    int degree[8] = {3,3,3,3, 3,3,3,3}; 
	int num_rvole[8] = {4325379, 6799363, 6733827, 4767747, 3391491, 2916355, 2686979, 2392067};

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

    int batchSize = slot_count / featureNum;
	double last_Coeff = 0 - learnRate / batchSize;
    vector<int> offsets;
	for (int offset = 0; offset < log2(featureNum + 1); offset++) {
		offsets.push_back(pow(2, offset));
		offsets.push_back(0 - pow(2, offset));
	}
	for (int offset = log2(featureNum + 1), i = 0; i < log2(batchSize); i++) {
		offsets.push_back(pow(2, offset + i));
	}

    //generate const matrix with first col is a const, and other cols are 0-cols.
	//currently we use the degree 3 simulation of sigmoid: 
	//	0.5 + 0.15012* z - 0.0015930078125*  z^3    
	Plaintext plain_half;
	Plaintext plain_one;
	Plaintext plain_one_coeff_1;
	Plaintext plain_one_coeff_3;
    double scale = pow(2.0, 48);
    double scale2 = scale*scale;
	Plaintext plain_last_Coeff;
	encoder.encode(last_Coeff, scale, plain_last_Coeff);
	auto pdata_last_coeff = plain_last_Coeff.data();

    vector<double> weights;
	weights.reserve(slot_count);
	for (int i = 0; i < slot_count; i++)
	{
		weights.push_back(0);
	}
	Plaintext plain_weights;
	encoder.encode(weights, scale2, plain_weights);
	Ciphertext encrypted_weights;
	//in case of model update, we need the initial weight be encrypted
	encryptor.encrypt(plain_weights, encrypted_weights);
    Ciphertext encrypted_weights_original = encrypted_weights;
    auto edata_weight0 = encrypted_weights_original.data(0);
    auto edata_weight1 = encrypted_weights_original.data(1);

    ifstream fin;
	fin.open(filePath, ios::in);
    if(!fin.is_open())
        cout << "Cannot open the file!\n";
	//omit the header line of csv file
	string value;
	getline(fin, value);

    /*	generate encrypted_features with scale:

                f00, f01,f02 ...f0n
                f10, f11, ...
                ...
                fm0, ...        fmn

        and encrypted negatelabels with scale2

                -L0, -L0,-L0 ...-L0
                -L1, -L1, ...
                ...
                -Lm, ...        -Lm

            m=batchSize, n=15
    */
    Ciphertext encrypted_features, encrypted_negatelabels;
    generateEncryptedBatch(fin, encoder, encryptor, scale, scale2, featureNum, batchSize, encrypted_features, encrypted_negatelabels); // encrypted_features, encrypted_negatelabels: depth 0
    Ciphertext encrypted_features_original = encrypted_features, encrypted_negatelabels_original = encrypted_negatelabels;  
    auto edata_features0 = encrypted_features_original.data(0);
    auto edata_features1 = encrypted_features_original.data(1);
    auto edata_negatelabels0 = encrypted_negatelabels_original.data(0);
    auto edata_negatelabels1 = encrypted_negatelabels_original.data(1);

	cout << "========================== Trainning ============================" << endl;
	Plaintext plain_result;
	vector<double> result;
    auto seal_start = clock_start();
    // start training
    // currently only support 1-round training

	Ciphertext encrypted_z;
	evaluator.multiply(encrypted_weights, encrypted_features, encrypted_z); // encrypted_z: depth 0
	evaluator.relinearize_inplace(encrypted_z, relin_keys);

	/*sum rows to 1st col:
		z=
			∑wi*f0i, ...
			∑wi*f1i, ...
			...
			∑wi*fmi, ...
	*/
	for (int offset = 0; offset < log2(featureNum); offset++) {
		Ciphertext rotate;
		evaluator.rotate_vector(encrypted_z, pow(2, offset), gal_keys, rotate);
		evaluator.add_inplace(encrypted_z, rotate);
	}
	evaluator.rescale_to_next_inplace(encrypted_z);  // encrypted_z: depth 1

	
	
    double seal_time = time_from(seal_start); 

	/*generate
		-α/m  * coeff1* z0, 0, 0 ...0
		-α/m  * coeff1* z1, 0, 0 ...0
		...
		-α/m  * coeff1* zm, 0, 0 ...0
	*/
	generateConstMatrix(encoder, plain_one, encrypted_z.parms_id(), slot_count, featureNum, scale, 1); //used to generate z and z^2
	generateConstMatrix(encoder, plain_one_coeff_1, encrypted_z.parms_id(), slot_count, featureNum, scale, 0.15012*last_Coeff);  //used to generate − 0.15012* z
	generateConstMatrix(encoder, plain_one_coeff_3, encrypted_z.parms_id(), slot_count, featureNum, scale, -0.0015930078125*last_Coeff); //used to generate 0.0015930078125* z^3
    auto pdata_one = plain_one.data();
    auto pdata_one_coeff_1 = plain_one_coeff_1.data();
    auto pdata_one_coeff_3 = plain_one_coeff_3.data();

	seal_start = clock_start();
	Ciphertext encrypted_z_mul_coeff1;
	evaluator.multiply_plain(encrypted_z, plain_one_coeff_1, encrypted_z_mul_coeff1); // encrypted_z_mul_coeff1: depth 1
	evaluator.rescale_to_next_inplace(encrypted_z_mul_coeff1);  // encrypted_z_mul_coeff1: depth 2 

	/*generate
		-α/m  * coeff3* z0, 0, 0 ...0
		-α/m  * coeff3* z1, 0, 0 ...0
		...
		-α/m  * coeff3* zm, 0, 0 ...0
	*/
	Ciphertext encrypted_z_mul_coeff3;
	evaluator.multiply_plain(encrypted_z, plain_one_coeff_3, encrypted_z_mul_coeff3); // encrypted_z_mul_coeff3: depth 1
	evaluator.rescale_to_next_inplace(encrypted_z_mul_coeff3);  // encrypted_z_mul_coeff3: depth 2   


	/*generate
			z0, 0, 0 ...0
			z1, 0, 0 ...0
		...
			zm, 0, 0 ...0
	*/
	evaluator.multiply_plain_inplace(encrypted_z, plain_one);
	evaluator.rescale_to_next_inplace(encrypted_z);  // encrypted_z: depth 2


	/*do sigmoid:*/
	/*generate
		z0^2 ,...
		z1^2 ,...
		...
		zm^2 ,...
	*/
	Ciphertext encrypted_z2;
	evaluator.rescale_to_next(encrypted_z, encrypted_z2);   // encrypted_z2: depth 3
	evaluator.square_inplace(encrypted_z2);   
	evaluator.relinearize_inplace(encrypted_z2, relin_keys);

	/*generate
		-α/m  * coeff3* z0*z0^2 ,...
		-α/m  * coeff3* z1*z1^2 ,...
		...
		-α/m  * coeff3* zm*zm^2 ,...
	*/
	evaluator.mod_switch_to_inplace(encrypted_z_mul_coeff3, encrypted_z2.parms_id());   // encrypted_z_mul_coeff3: depth 3
	evaluator.rescale_to_next_inplace(encrypted_z_mul_coeff3);  // encrypted_z_mul_coeff3: depth 4
	evaluator.rescale_to_next_inplace(encrypted_z2);      // encrypted_z2: depth 4
	evaluator.multiply_inplace(encrypted_z_mul_coeff3, encrypted_z2); 
	evaluator.relinearize_inplace(encrypted_z_mul_coeff3, relin_keys);
	seal_time += time_from(seal_start);


	/*generate
		-α/m  * (0.5+coeff1* z0),...
		-α/m  * (0.5+coeff1* z1),...
		...
		-α/m  * (0.5+coeff1* zm),...
	*/

	generateConstMatrix(encoder, plain_half, encrypted_z_mul_coeff1.parms_id(),  slot_count, featureNum, encrypted_z_mul_coeff1.scale(), 0.5*last_Coeff); // plain_half: depth 2
	auto pdata_half = plain_half.data();

	/*generate
		-α/m  * (0.5+coeff1* z0+coeff3* z0*z0^2)...
		-α/m  * (0.5+coeff1* z1+coeff3* z1*z1^2)...
		...
		-α/m  * (0.5+coeff1* zm+coeff3* zm*zm^2)...
	*/
	seal_start = clock_start();
	evaluator.add_plain_inplace(encrypted_z_mul_coeff1, plain_half);
	evaluator.mod_switch_to_inplace(encrypted_z_mul_coeff1, encrypted_z_mul_coeff3.parms_id());// encrypted_z_mul_coeff1: depth 4
	encrypted_z_mul_coeff1.scale() = encrypted_z_mul_coeff3.scale();
	evaluator.add(encrypted_z_mul_coeff1, encrypted_z_mul_coeff3, encrypted_z); // encrypted_z: depth 4
	// end of sigmoid
	
	//copy 1st col to 2~16th cols
	for (int offset = 0; offset < log2(featureNum); offset++) {
		Ciphertext rotate;
		evaluator.rotate_vector(encrypted_z, 0 - pow(2, offset), gal_keys, rotate);
		evaluator.add_inplace(encrypted_z, rotate);
	}

	/*generate
		α/m  * y0,...
		α/m  * y1,...
		...
		α/m  * ym,...
	*/
	evaluator.multiply_plain_inplace(encrypted_negatelabels, plain_last_Coeff);
	evaluator.rescale_to_next_inplace(encrypted_negatelabels); // encrypted_negatelabels: depth 1

	/*generate
		-α/m  * (σ(z0)- y0),...
		-α/m  * (σ(z1)- y1),...
		...
		-α/m  * (σ(zm)- ym),...
	*/
	evaluator.mod_switch_to_inplace(encrypted_negatelabels, encrypted_z.parms_id());  // encrypted_negatelabels: depth 4
	encrypted_negatelabels.scale() = encrypted_z.scale();
	evaluator.add_inplace(encrypted_z, encrypted_negatelabels);


	/*generate
		-α/m  * (σ(z0)- y0)x0,...
		-α/m  * (σ(z1)- y1)x1,...
		...
		-α/m  * (σ(zm)- ym)x2,...
	*/
	evaluator.rescale_to_next_inplace(encrypted_z); // encrypted_z: depth 5
	evaluator.mod_switch_to_inplace(encrypted_features, encrypted_z.parms_id());  // encrypted_features: depth 5
	encrypted_features.scale() = encrypted_z.scale() = pow(2.0, 47);
	evaluator.multiply_inplace(encrypted_z, encrypted_features);
	evaluator.relinearize_inplace(encrypted_z, relin_keys);

	/*sum cols to rows: */
	for (int offset = log2(featureNum + 1), i = 0; i < log2(batchSize); i++) {
		Ciphertext rotate;
		evaluator.rotate_vector(encrypted_z, pow(2, offset + i), gal_keys, rotate);
		evaluator.add_inplace(encrypted_z, rotate);
	}

	/*now we got -gradient=
		-α/m  * ∑(σ(zi)- yi)xi,...
		-α/m  * ∑(σ(zi)- yi)xi,...
		...
		-α/m  * ∑(σ(zi)- yi)xi,...
	*/
	evaluator.rescale_to_next_inplace(encrypted_z); // encrypted_z: depth 6

	Ciphertext ct_check = encrypted_z;
	auto coe_check0 = ct_check.data(0);
	auto coe_check1 = ct_check.data(1);

	//update weight=weight-gradient
	evaluator.rescale_to_next_inplace(encrypted_weights); // encrypted_weights: depth 1
	encrypted_weights.scale() = encrypted_z.scale();
	evaluator.mod_switch_to_inplace(encrypted_weights, encrypted_z.parms_id()); // encrypted_weight: depth 6
	evaluator.add_inplace(encrypted_weights, encrypted_z);

	auto results0 = encrypted_weights.data(0);
	auto results1 = encrypted_weights.data(1);

	seal_time += time_from(seal_start);
	cout << "HE time: " << seal_time/1000.0 << " ms\n";


    volezk * ZKP = new volezk(N, NumFields, PrimeFields, omega, degree);
    
    
	vector<int> posindex = {0,1,2,3,4,5,6,7,7,0,1,2,3,4,5,6,7,7,0,1,2,3,4,5,6,7,7,0,1,2,3,4,5,6,7,7,0,1,2,3,4,5,6,7,7,6,6,5,5,5,5,5,5,4,4,0,1,2,3,4,4,3,3,3,3,0,1,2,3,3,0,1,2,3,3,0,1,2,3,3,0,1,2,3,3,0,1,2,3,3,6,6,2,2,0,1,2,2,0,1,2,2,0,1,2,2,0,1,2,2,0,1,2,2,0,1,2,2,0,1,2,2,0,1,2,2,0,1,2,2,0,1,2,2,1,1,6,6};
    int num_mods = posindex.size();
    vector<vector<int>> fieldindex = {{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7,0},{1,2,3,4,5,6,7},{1,2,3,4,5,6,7},{1,2,3,4,5,6},{1,2,3,4,5,6},{1,2,3,4,5,6},{1,2,3,4,5,6},{1,2,3,4,5,6},{1,2,3,4,5,6},{1,2,3,4,5},{1,2,3,4,5},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4,0},{1,2,3,4},{1,2,3,4},{1,2,3,4},{1,2,3,4},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,0},{1,2,3,4,5,6,7},{1,2,3,4,5,6,7},{1,2,3},{1,2,3},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2,0},{1,2},{1,2},{1,2,3,4,5,6,7},{1,2,3,4,5,6,7}};
    vector<int> num_fields;
    for(int i = 0; i < fieldindex.size(); ++i){
        num_fields.emplace_back(fieldindex[i].size());
    }

	auto start = clock_start();
	ZKP->trusted_dealer_for_rvole(num_rvole, 115949696); 
    ZKP->preprocessing_other_than_rvole(); 
	ZKP->trusted_dealer_for_EQTMOD(num_mods, posindex, fieldindex, num_fields);
    double prep_time = time_from(start);
    cout << "Prep time: " << prep_time/1000.0 << " ms\n";
    

    // prover's action
	cout << "========================== Proving ============================" << endl;
    start = clock_start();

    // authenticate inputs
    vec_vec_zz_p proofs_delta_features0, proofs_delta_features1, proofs_delta_weight0, proofs_delta_weight1, proofs_delta_neglabels0, proofs_delta_neglabels1;
    vec_vec_zz_p features0_auth, features1_auth, neglabels0_auth, neglabels1_auth, weight0_auth, weight1_auth;
    vector<zz_pE*> mactag_features0, mactag_features1, mactag_neglabels0, mactag_neglabels1, mactag_weight0, mactag_weight1;
    ZKP->provemsg_Auth(NumFields-1, edata_features0, proofs_delta_features0, features0_auth, mactag_features0);
    ZKP->provemsg_Auth(NumFields-1, edata_features1, proofs_delta_features1, features1_auth, mactag_features1);
    ZKP->provemsg_Auth(NumFields-1, edata_weight0, proofs_delta_weight0, weight0_auth, mactag_weight0);
    ZKP->provemsg_Auth(NumFields-1, edata_weight1, proofs_delta_weight1, weight1_auth, mactag_weight1);
    ZKP->provemsg_Auth(NumFields-1, edata_negatelabels0, proofs_delta_neglabels0, neglabels0_auth, mactag_neglabels0);
    ZKP->provemsg_Auth(NumFields-1, edata_negatelabels1, proofs_delta_neglabels1, neglabels1_auth, mactag_neglabels1);

    // Fiat-Shamir
	auto fs_start = clock_start();
    int data_for_hash_size = 6*(NumFields-1)*N;
    long data_for_hash[data_for_hash_size];
    for(int i = 0; i < NumFields-1; ++i){
        ZKP->SwitchMod(i+1);
        for(int j = 0; j < N; ++j){
            data_for_hash[i*N+j] = proofs_delta_features0[i][j]._zz_p__rep;
            data_for_hash[(NumFields-1)*N+ i*N+j] = proofs_delta_features1[i][j]._zz_p__rep;
            data_for_hash[2*(NumFields-1)*N+ i*N+j] = proofs_delta_weight0[i][j]._zz_p__rep;
            data_for_hash[3*(NumFields-1)*N+ i*N+j] = proofs_delta_weight1[i][j]._zz_p__rep;
            data_for_hash[4*(NumFields-1)*N+ i*N+j] = proofs_delta_neglabels0[i][j]._zz_p__rep;
            data_for_hash[5*(NumFields-1)*N+ i*N+j] = proofs_delta_neglabels1[i][j]._zz_p__rep;
        }
    }
   	memset(data_for_hash, 0, sizeof(data_for_hash));
    unsigned char prg_seed[32];
    int length_seed = 32; 
    Hash::hash_once(prg_seed, data_for_hash, sizeof(data_for_hash));
	double fs_time = time_from(fs_start);

	proofs pi;
    pi.NumFields = NumFields;
    pi.init();
	// prove "ckks.multiply" on encrypted_features and encrypted_weights
	vec_vec_zz_p d0_auth, d1_auth, d2_auth;
	vector<zz_pE*> mactag_d0, mactag_d1, mactag_d2;
	auxproofs_mult proofs_mult_1;
	ZKP->provemsg_ciphertext_mult(NumFields-1, features0_auth, features1_auth, weight0_auth, weight1_auth, mactag_features0, mactag_features1, mactag_weight0, mactag_weight1, prg_seed, length_seed, proofs_mult_1, pi,
				d0_auth, d1_auth, d2_auth, mactag_d0, mactag_d1, mactag_d2);
	// prove "ckks.relin" on d0_auth, d1_auth, d2_auth
	vec_vec_zz_p z0_auth, z1_auth;
	vector<zz_pE*> mactag_z0, mactag_z1;
	auxproofs_ks proofs_relin_1;
	vector<auxproofs_mod> proofs_mod(num_mods);
	proofs_relin_1.m = NumFields-1;
	proofs_relin_1.init();
	auto rlk = relin_keys.key(2);
	ZKP->provemsg_ciphertext_relin(NumFields-1, d0_auth, d1_auth, d2_auth, mactag_d0, mactag_d1, mactag_d2, prg_seed, length_seed, context, parms, rlk, proofs_relin_1, proofs_mod, pi, z0_auth, z1_auth, mactag_z0, mactag_z1);

	// prove "ckks.rorate" on z0_auth, z1_auth
	int iternum1 = static_cast<int>(log2(featureNum));
	auxproofs_ks proofs_rotate_1[iternum1];
	for (int offset = 0; offset < log2(featureNum); offset++) {
		proofs_rotate_1[offset].m = NumFields-1;
		proofs_rotate_1[offset].init();
		vec_vec_zz_p temp0, temp1;
		vector<zz_pE*> mactag_temp0, mactag_temp1;
		ZKP->provemsg_ciphertext_rotate(NumFields-1, z0_auth, z1_auth, mactag_z0, mactag_z1, int(pow(2, offset)),prg_seed, length_seed, context, parms, gal_keys, proofs_rotate_1[offset], proofs_mod, pi, temp0, temp1, mactag_temp0, mactag_temp1);
		ZKP->provemsg_ciphertext_add_inline(NumFields-1, temp0, temp1, mactag_temp0, mactag_temp1, z0_auth, z1_auth, mactag_z0, mactag_z1);
	}

	// prove "ckks.rescale" on z0_auth, z1_auth
	auxproofs_ms proofs_ms[11]; // In this example, we need 11 proofs_ms
	int ms_fields_1[NumFields-1];
	for(int i = 0; i < NumFields-1; ++i){
		ms_fields_1[i] = i+1;
	}
	vec_vec_zz_p z0_depth1, z1_depth1;
	vector<zz_pE*> mactag_z0_depth1, mactag_z1_depth1;
	ZKP->provemsg_ciphertext_modswitch(ms_fields_1, NumFields-1, z0_auth, z1_auth, mactag_z0, mactag_z1, context, parms, prg_seed, length_seed, proofs_ms[0], proofs_mod, pi, z0_depth1, z1_depth1, mactag_z0_depth1, mactag_z1_depth1);

	// prove "ckks.multiply_plain" on z0_depth1, z1_depth1 and pdata_one_coeff_1
	vec_vec_zz_p zmul0_coeff1_depth1, zmul1_coeff1_depth1;
	vector<zz_pE*> mactag_zmul0_coeff1_depth1, mactag_zmul1_coeff1_depth1;
	zmul0_coeff1_depth1.SetLength(NumFields-2);
	zmul1_coeff1_depth1.SetLength(NumFields-2);
	mactag_zmul0_coeff1_depth1.resize(NumFields-2);
	mactag_zmul1_coeff1_depth1.resize(NumFields-2);
	for(int i = 0; i < NumFields-2; ++i){
		zmul0_coeff1_depth1[i].SetLength(N);
		zmul1_coeff1_depth1[i].SetLength(N);
		mactag_zmul0_coeff1_depth1[i] = new zz_pE[N];
		mactag_zmul1_coeff1_depth1[i] = new zz_pE[N];
	}
	ZKP->provemsg_ciphertext_mult_plain(NumFields-2, z0_depth1, z1_depth1, mactag_z0_depth1, mactag_z1_depth1, pdata_one_coeff_1, zmul0_coeff1_depth1, zmul1_coeff1_depth1, mactag_zmul0_coeff1_depth1, mactag_zmul1_coeff1_depth1);
	// prove "ckks.rescale" on zmul0_coeff1_depth1, zmul1_coeff1_depth1
	vec_vec_zz_p zmul0_coeff1_depth2, zmul1_coeff1_depth2;
	vector<zz_pE*> mactag_zmul0_coeff1_depth2, mactag_zmul1_coeff1_depth2;
	int ms_fields_2[NumFields-2];
	for(int i = 0; i < NumFields-2; ++i){
		ms_fields_2[i] = i+1;
	}
	ZKP->provemsg_ciphertext_modswitch(ms_fields_2, NumFields-2, zmul0_coeff1_depth1, zmul1_coeff1_depth1, mactag_zmul0_coeff1_depth1, mactag_zmul1_coeff1_depth1, context, parms, prg_seed, length_seed, proofs_ms[1], proofs_mod, pi, 
			zmul0_coeff1_depth2, zmul1_coeff1_depth2, mactag_zmul0_coeff1_depth2, mactag_zmul1_coeff1_depth2);
	
	// prove "ckks.multiply_plain" on z0_depth1, z1_depth1 and pdata_one_coeff_3
	vec_vec_zz_p zmul0_coeff3_depth1, zmul1_coeff3_depth1;
	vector<zz_pE*> mactag_zmul0_coeff3_depth1, mactag_zmul1_coeff3_depth1;
	zmul0_coeff3_depth1.SetLength(NumFields-2);
	zmul1_coeff3_depth1.SetLength(NumFields-2);
	mactag_zmul0_coeff3_depth1.resize(NumFields-2);
	mactag_zmul1_coeff3_depth1.resize(NumFields-2);
	for(int i = 0; i < NumFields-2; ++i){
		zmul0_coeff3_depth1[i].SetLength(N);
		zmul1_coeff3_depth1[i].SetLength(N);
		mactag_zmul0_coeff3_depth1[i] = new zz_pE[N];
		mactag_zmul1_coeff3_depth1[i] = new zz_pE[N];
	}
	ZKP->provemsg_ciphertext_mult_plain(NumFields-2, z0_depth1, z1_depth1, mactag_z0_depth1, mactag_z1_depth1, pdata_one_coeff_3, zmul0_coeff3_depth1, zmul1_coeff3_depth1, mactag_zmul0_coeff3_depth1, mactag_zmul1_coeff3_depth1);
	// prove "ckks.rescale" on zmul0_coeff3_depth1, zmul1_coeff3_depth1
	vec_vec_zz_p zmul0_coeff3_depth2, zmul1_coeff3_depth2;
	vector<zz_pE*> mactag_zmul0_coeff3_depth2, mactag_zmul1_coeff3_depth2;
	ZKP->provemsg_ciphertext_modswitch(ms_fields_2, NumFields-2, zmul0_coeff3_depth1, zmul1_coeff3_depth1, mactag_zmul0_coeff3_depth1, mactag_zmul1_coeff3_depth1, context, parms, prg_seed, length_seed, proofs_ms[2], proofs_mod, pi, 
			zmul0_coeff3_depth2, zmul1_coeff3_depth2, mactag_zmul0_coeff3_depth2, mactag_zmul1_coeff3_depth2);
	
	
	// prove "ckks.multiply_plain" on z0_depth1, z1_depth1 and pdata_one (update z0_depth1, z1_depth1)
	ZKP->provemsg_ciphertext_mult_plain(NumFields-2, z0_depth1, z1_depth1, mactag_z0_depth1, mactag_z1_depth1, pdata_one, z0_depth1, z1_depth1, mactag_z0_depth1, mactag_z1_depth1);
	// prove "ckks.rescale" on z0_depth1, z1_depth1
	vec_vec_zz_p z0_depth2, z1_depth2;
	vector<zz_pE*> mactag_z0_depth2, mactag_z1_depth2;
	ZKP->provemsg_ciphertext_modswitch(ms_fields_2, NumFields-2, z0_depth1, z1_depth1, mactag_z0_depth1, mactag_z1_depth1, context, parms, prg_seed, length_seed, proofs_ms[3], proofs_mod, pi, 
			z0_depth2, z1_depth2, mactag_z0_depth2, mactag_z1_depth2);
	
	// prove sigmoid
	// prove "ckks.rescale" on z0_depth2, z1_depth2
	vec_vec_zz_p z0_depth3, z1_depth3;
	vector<zz_pE*> mactag_z0_depth3, mactag_z1_depth3;
	int ms_fields_3[NumFields-3];
	for(int i = 0; i < NumFields-3; ++i){
		ms_fields_3[i] = i+1;
	}
	ZKP->provemsg_ciphertext_modswitch(ms_fields_3, NumFields-3, z0_depth2, z1_depth2, mactag_z0_depth2, mactag_z1_depth2, context, parms, prg_seed, length_seed, proofs_ms[4], proofs_mod, pi, 
			z0_depth3, z1_depth3, mactag_z0_depth3, mactag_z1_depth3);
	// prove "ckks.square" on z0_depth3, z1_depth3
	auxproofs_mult proofs_mult_2;
	vec_vec_zz_p d0_z2, d1_z2, d2_z2;
	vector<zz_pE*> mactag_d0_z2, mactag_d1_z2, mactag_d2_z2;
	ZKP->provemsg_ciphertext_mult(NumFields-4, z0_depth3, z1_depth3, z0_depth3, z1_depth3, mactag_z0_depth3, mactag_z1_depth3, mactag_z0_depth3, mactag_z1_depth3, prg_seed, length_seed, proofs_mult_2, pi,
				d0_z2, d1_z2, d2_z2, mactag_d0_z2, mactag_d1_z2, mactag_d2_z2);
	// prove "ckks.relin" on d0_z2, d1_z2, d2_z2
	vec_vec_zz_p zsquare0_auth, zsquare1_auth;
	vector<zz_pE*> mactag_zsquare0, mactag_zsquare1;
	auxproofs_ks proofs_relin_2;
	proofs_relin_2.m = NumFields-4;
	proofs_relin_2.init();
	ZKP->provemsg_ciphertext_relin(NumFields-4, d0_z2, d1_z2, d2_z2, mactag_d0_z2, mactag_d1_z2, mactag_d2_z2, prg_seed, length_seed, context, parms, rlk, proofs_relin_2, proofs_mod, pi, zsquare0_auth, zsquare1_auth, mactag_zsquare0, mactag_zsquare1);
	// prove "ckks.rescale" on zsquare0_auth, zsquare1_auth
	vec_vec_zz_p zsquare0_depth4, zsquare1_depth4;
	vector<zz_pE*> mactag_zsquare0_depth4, mactag_zsquare1_depth4;
	int ms_fields_4[NumFields-4];
	for(int i = 0; i < NumFields-4; ++i){
		ms_fields_4[i] = i+1;
	}
	ZKP->provemsg_ciphertext_modswitch(ms_fields_4, NumFields-4, zsquare0_auth, zsquare1_auth, mactag_zsquare0, mactag_zsquare1, context, parms, prg_seed, length_seed, proofs_ms[5], proofs_mod, pi, 
			zsquare0_depth4, zsquare1_depth4, mactag_zsquare0_depth4, mactag_zsquare1_depth4);
	
	
	
	// prove "ckks.modswtich_drop" on zmul0_coeff3_depth2, zmul1_coeff3_depth2 to depth3
	ZKP->provemsg_ciphertext_modswitch_drop_inline(NumFields-3, 1, zmul0_coeff3_depth2, zmul1_coeff3_depth2, mactag_zmul0_coeff3_depth2, mactag_zmul1_coeff3_depth2);
	// prove "ckks.rescale" on zmul0_coeff3_depth2, zmul1_coeff3_depth2
	vec_vec_zz_p zmul0_coeff3_depth4, zmul1_coeff3_depth4;
	vector<zz_pE*> mactag_zmul0_coeff3_depth4, mactag_zmul1_coeff3_depth4;
	ZKP->provemsg_ciphertext_modswitch(ms_fields_4, NumFields-4, zmul0_coeff3_depth2, zmul1_coeff3_depth2, mactag_zmul0_coeff3_depth2, mactag_zmul1_coeff3_depth2, context, parms, prg_seed, length_seed, proofs_ms[6], proofs_mod, pi, 
			zmul0_coeff3_depth4, zmul1_coeff3_depth4, mactag_zmul0_coeff3_depth4, mactag_zmul1_coeff3_depth4);
	// prove "ckks.multipy" on zmul0_coeff3_depth4, zmul1_coeff3_depth4 and zsquare0_depth4, zsquare1_depth4
	auxproofs_mult proofs_mult_3;
	vec_vec_zz_p d0_z3, d1_z3, d2_z3;
	vector<zz_pE*> mactag_d0_z3, mactag_d1_z3, mactag_d2_z3;
	ZKP->provemsg_ciphertext_mult(NumFields-5, zmul0_coeff3_depth4, zmul1_coeff3_depth4, zsquare0_depth4, zsquare1_depth4, mactag_zmul0_coeff3_depth4, mactag_zmul1_coeff3_depth4, mactag_zsquare0_depth4, mactag_zsquare1_depth4, prg_seed, length_seed, proofs_mult_3, pi,
				d0_z3, d1_z3, d2_z3, mactag_d0_z3, mactag_d1_z3, mactag_d2_z3);
	// prove "ckks.relin" on d0_z3, d1_z3, d2_z3
	vec_vec_zz_p ztriple0_depth4, ztriple1_depth4;
	vector<zz_pE*> mactag_ztriple0_depth4, mactag_ztriple1_depth4;
	auxproofs_ks proofs_relin_3;
	proofs_relin_3.m = NumFields-5;
	proofs_relin_3.init();
	ZKP->provemsg_ciphertext_relin(NumFields-5, d0_z3, d1_z3, d2_z3, mactag_d0_z3, mactag_d1_z3, mactag_d2_z3, prg_seed, length_seed, context, parms, rlk, proofs_relin_3, proofs_mod, pi, ztriple0_depth4, ztriple1_depth4, mactag_ztriple0_depth4, mactag_ztriple1_depth4);
	// prove "ckks.add_plain" on zmul0_coeff1_depth2, zmul1_coeff1_depth2
	ZKP->provemsg_ciphertext_add_plain_inline(NumFields-3, pdata_half, zmul0_coeff1_depth2);
	// prove "ckks.modswitch_drop" on zmul0_coeff1_depth2, zmul1_coeff1_depth2 until it reaches depth4
	vec_vec_zz_p &zmul0_coeff1_depth4  = zmul0_coeff1_depth2, &zmul1_coeff1_depth4 = zmul1_coeff1_depth2;
	vector<zz_pE*> &mactag_zmul0_coeff1_depth4 = mactag_zmul0_coeff1_depth2, &mactag_zmul1_coeff1_depth4 = mactag_zmul1_coeff1_depth2;
	ZKP->provemsg_ciphertext_modswitch_drop_inline(NumFields-3, 2, zmul0_coeff1_depth4, zmul1_coeff1_depth4, mactag_zmul0_coeff1_depth4, mactag_zmul1_coeff1_depth4);
	// prove "ckks.add" on zmul0_coeff1_depth4, zmul1_coeff1_depth4 and ztriple0_depth4, ztriple1_depth4
	ZKP->provemsg_ciphertext_add_inline(NumFields-5, zmul0_coeff1_depth4, zmul1_coeff1_depth4, mactag_zmul0_coeff1_depth4, mactag_zmul1_coeff1_depth4, ztriple0_depth4, ztriple1_depth4, mactag_ztriple0_depth4, mactag_ztriple1_depth4);


	// prove "ckks.rotate"
	auxproofs_ks proofs_rotate_2[iternum1];
	for (int offset = 0; offset < log2(featureNum); offset++) {
		proofs_rotate_2[offset].m = NumFields-5;
		proofs_rotate_2[offset].init();
		vec_vec_zz_p temp0, temp1;
		vector<zz_pE*> mactag_temp0, mactag_temp1;
		ZKP->provemsg_ciphertext_rotate(NumFields-5, ztriple0_depth4, ztriple1_depth4, mactag_ztriple0_depth4, mactag_ztriple1_depth4, int(0- pow(2, offset)),prg_seed, length_seed, context, parms, gal_keys, proofs_rotate_2[offset], 
				proofs_mod, pi, temp0, temp1, mactag_temp0, mactag_temp1);
		ZKP->provemsg_ciphertext_add_inline(NumFields-5, temp0, temp1, mactag_temp0, mactag_temp1, ztriple0_depth4, ztriple1_depth4, mactag_ztriple0_depth4, mactag_ztriple1_depth4);
	}

	// prove "ckks.multiply_plain" on neglabels0_auth, neglabels1_auth and plain_last_Coeff (update neglabels0_auth, neglabels1_auth)
	ZKP->provemsg_ciphertext_mult_plain(NumFields-1, neglabels0_auth, neglabels1_auth, mactag_neglabels0, mactag_neglabels1, pdata_last_coeff, neglabels0_auth, neglabels1_auth, mactag_neglabels0, mactag_neglabels1);
	// prove "ckks.rescale" on neglabels0_auth, neglabels1_auth
	vec_vec_zz_p neglabels0_depth1, neglabels1_depth1;
	vector<zz_pE*> mactag_neglabels0_depth1, mactag_neglabels1_depth1;
	ZKP->provemsg_ciphertext_modswitch(ms_fields_1, NumFields-1, neglabels0_auth, neglabels1_auth, mactag_neglabels0, mactag_neglabels1, context, parms, prg_seed, length_seed, proofs_ms[7], proofs_mod, pi, 
			neglabels0_depth1, neglabels1_depth1, mactag_neglabels0_depth1, mactag_neglabels1_depth1);
	
	// prove "ckks.modswitch_drop" on neglabels0_depth1, neglabels1_depth1 until reaches depth4
	vec_vec_zz_p &neglabels0_depth4 = neglabels0_depth1, &neglabels1_depth4 = neglabels1_depth1;
	vector<zz_pE*> &mactag_neglabels0_depth4 = mactag_neglabels0_depth1, &mactag_neglabels1_depth4 = mactag_neglabels1_depth1;
	ZKP->provemsg_ciphertext_modswitch_drop_inline(NumFields-2, 3, neglabels0_depth4, neglabels1_depth4, mactag_neglabels0_depth4, mactag_neglabels1_depth4);
	// prove "ckks.add" on ztriple0_depth4, ztriple1_depth4 and neglabels0_depth4, neglabels1_depth4
	ZKP->provemsg_ciphertext_add_inline(NumFields-5, neglabels0_depth4, neglabels1_depth4, mactag_neglabels0_depth4, mactag_neglabels1_depth4, ztriple0_depth4, ztriple1_depth4, mactag_ztriple0_depth4, mactag_ztriple1_depth4);

	// prove "ckks.rescale" on ztriple0_depth4, ztriple1_depth4
	vec_vec_zz_p z0_depth5, z1_depth5;
	vector<zz_pE*> mactag_z0_depth5, mactag_z1_depth5;
	int ms_fields_5[NumFields-5];
	for(int i = 0; i < NumFields-5; ++i){
		ms_fields_5[i] = i+1;
	}
	ZKP->provemsg_ciphertext_modswitch(ms_fields_5, NumFields-5, ztriple0_depth4, ztriple1_depth4, mactag_ztriple0_depth4, mactag_ztriple1_depth4, context, parms, prg_seed, length_seed, proofs_ms[8], proofs_mod, pi, 
			z0_depth5, z1_depth5, mactag_z0_depth5, mactag_z1_depth5);
	
	// prove "ckks.modswitch_drop" on features0_auth, features1_auth until reaches depth5
	vec_vec_zz_p &features0_depth5 = features0_auth, &features1_depth5 = features1_auth;
	vector<zz_pE*> &mactag_features0_depth5 = mactag_features0, &mactag_features1_depth5 = mactag_features1;
	ZKP->provemsg_ciphertext_modswitch_drop_inline(NumFields-1, 5, features0_depth5, features1_depth5, mactag_features0_depth5, mactag_features1_depth5);

	// prove "ckks.multiply" on z0_depth5, z1_depth5 and features0_depth5, features_depth5
	auxproofs_mult proofs_mult_4;
	vec_vec_zz_p d0_z_mul_feat, d1_z_mul_feat, d2_z_mul_feat;
	vector<zz_pE*> mactag_d0_z_mul_feat, mactag_d1_z_mul_feat, mactag_d2_z_mul_feat;
	ZKP->provemsg_ciphertext_mult(NumFields-6, z0_depth5, z1_depth5, features0_depth5, features1_depth5, mactag_z0_depth5, mactag_z1_depth5, mactag_features0_depth5, mactag_features1_depth5, prg_seed, length_seed, proofs_mult_4, pi,
				d0_z_mul_feat, d1_z_mul_feat, d2_z_mul_feat, mactag_d0_z_mul_feat, mactag_d1_z_mul_feat, mactag_d2_z_mul_feat);
	// prove "ckks.relin" on d0_z_mul_feat, d1_z_mul_feat, d2_z_mul_feat
	vec_vec_zz_p z_mul_feat0_depth5, z_mul_feat1_depth5;
	vector<zz_pE*> mactag_z_mul_feat0_depth5, mactag_z_mul_feat1_depth5;
	auxproofs_ks proofs_relin_4;
	proofs_relin_4.m = NumFields-6;
	proofs_relin_4.init();
	ZKP->provemsg_ciphertext_relin(NumFields-6, d0_z_mul_feat, d1_z_mul_feat, d2_z_mul_feat, mactag_d0_z_mul_feat, mactag_d1_z_mul_feat, mactag_d2_z_mul_feat, prg_seed, length_seed, context, parms, rlk, 
			proofs_relin_4, proofs_mod, pi, z_mul_feat0_depth5, z_mul_feat1_depth5, mactag_z_mul_feat0_depth5, mactag_z_mul_feat1_depth5);
	
	// prove "ckks.rotate"
	int iternum2 = int(log2(batchSize));
	auxproofs_ks proofs_rotate_3[iternum2];
	for (int offset = log2(featureNum + 1), i = 0; i < log2(batchSize); i++) {
		proofs_rotate_3[i].m = NumFields-6;
		proofs_rotate_3[i].init();
		vec_vec_zz_p temp0, temp1;
		vector<zz_pE*> mactag_temp0, mactag_temp1;
		ZKP->provemsg_ciphertext_rotate(NumFields-6, z_mul_feat0_depth5, z_mul_feat1_depth5, mactag_z_mul_feat0_depth5, mactag_z_mul_feat1_depth5, int(pow(2, offset + i)),prg_seed, length_seed, context, parms, gal_keys, proofs_rotate_3[i], proofs_mod,
				pi, temp0, temp1, mactag_temp0, mactag_temp1);
		ZKP->provemsg_ciphertext_add_inline(NumFields-6, temp0, temp1, mactag_temp0, mactag_temp1, z_mul_feat0_depth5, z_mul_feat1_depth5, mactag_z_mul_feat0_depth5, mactag_z_mul_feat1_depth5);
	}

	// prove "ckks.rescale" on z_mul_feat0_depth5, z_mul_feat1_depth5
	vec_vec_zz_p z0_depth6, z1_depth6;
	vector<zz_pE*> mactag_z0_depth6, mactag_z1_depth6;
	int ms_fields_6[NumFields-6];
	for(int i = 0; i < NumFields-6; ++i){
		ms_fields_6[i] = i+1;
	}
	ZKP->provemsg_ciphertext_modswitch(ms_fields_6, NumFields-6, z_mul_feat0_depth5, z_mul_feat1_depth5, mactag_z_mul_feat0_depth5, mactag_z_mul_feat1_depth5, context, parms, prg_seed, length_seed, proofs_ms[9], proofs_mod, pi, 
			z0_depth6, z1_depth6, mactag_z0_depth6, mactag_z1_depth6);
	
	
	// prove "ckks.rescale" on weight0_auth, weight1_auth to depth1
	vec_vec_zz_p weight0_depth6, weight1_depth6;
	vector<zz_pE*> mactag_weight0_depth6, mactag_weight1_depth6;
	ZKP->provemsg_ciphertext_modswitch(ms_fields_1, NumFields-1, weight0_auth, weight1_auth, mactag_weight0, mactag_weight1, context, parms, prg_seed, length_seed, proofs_ms[10], proofs_mod, pi, 
			weight0_depth6, weight1_depth6, mactag_weight0_depth6, mactag_weight1_depth6);
	// prove "ckks.modswitch_drop" to reach depth6
	ZKP->provemsg_ciphertext_modswitch_drop_inline(NumFields-2, 6, weight0_depth6, weight1_depth6, mactag_weight0_depth6, mactag_weight1_depth6);
	
	// prove "ckks.add" on weight0_depth6, weight1_depth6 and z0_depth6, z1_depth6
	ZKP->provemsg_ciphertext_add_inline(NumFields-7, z0_depth6, z1_depth6, mactag_z0_depth6, mactag_z1_depth6, weight0_depth6, weight1_depth6, mactag_weight0_depth6, mactag_weight1_depth6);

	ZKP->merge_proofs(pi);
   
    double prover_time = time_from(start);
    cout << "prover time: " << prover_time/1000.0 << " ms\n";

	// calculating the proof size
	// authenticate input
    long proofs_size_bits = 6*(NumFields-1)*N*sizeof(long)*8;
    // multiplication proofs
    proofs_size_bits += proofs_mult_1.bits();
	proofs_size_bits += proofs_mult_2.bits();
	proofs_size_bits += proofs_mult_3.bits();
	proofs_size_bits += proofs_mult_4.bits();
    // relin proofs
	proofs_size_bits += proofs_relin_1.bits();
	proofs_size_bits += proofs_relin_2.bits();
	proofs_size_bits += proofs_relin_3.bits();
	proofs_size_bits += proofs_relin_4.bits();
	// modswitch proofs
	for(int i = 0; i <11; ++i){
		proofs_size_bits += proofs_ms[i].bits();
	}
	// rotate proofs
	for(int i = 0; i < iternum1; ++i){
		proofs_size_bits += proofs_rotate_1[i].bits();
		proofs_size_bits += proofs_rotate_2[i].bits();
	}
	for(int i = 0; i < iternum2; ++i){
		proofs_size_bits += proofs_rotate_3[i].bits();
	}
	// proofs
	proofs_size_bits += pi.bits();
	for(int j = 0; j < ZKP->consumed_point_mod_prove; ++j){
        proofs_size_bits += proofs_mod[j].bits();
    }
    double proofs_size_bytes = proofs_size_bits/8.0;
    cout << "proof size: " << proofs_size_bytes/(1024.0*1024.0) << " Mbytes\n";


	cout << "========================== Verifying ============================" << endl;
	start = clock_start();
	vector<zz_pE*> mackey_features0, mackey_features1, mackey_neglabels0, mackey_neglabels1, mackey_weight0, mackey_weight1;
	ZKP->verifymsg_Auth(NumFields-1, proofs_delta_features0, mackey_features0);
	ZKP->verifymsg_Auth(NumFields-1, proofs_delta_features1, mackey_features1);

	ZKP->verifymsg_Auth(NumFields-1, proofs_delta_weight0, mackey_weight0);
	ZKP->verifymsg_Auth(NumFields-1, proofs_delta_weight1, mackey_weight1);
	ZKP->verifymsg_Auth(NumFields-1, proofs_delta_neglabels0, mackey_neglabels0);
	ZKP->verifymsg_Auth(NumFields-1, proofs_delta_neglabels1, mackey_neglabels1);

	vproofs vpi;
    vpi.NumFields = NumFields;
    vpi.init();
	// verify "ckks.mult"
	vector<zz_pE*> mackey_d0, mackey_d1, mackey_d2;
	ZKP->verifymsg_ciphertext_mult(NumFields-1, mackey_features0, mackey_features1, mackey_weight0, mackey_weight1, prg_seed, length_seed, proofs_mult_1, vpi,
            mackey_d0, mackey_d1, mackey_d2);
	// verify "ckks.relin"
	vector<zz_pE*> mackey_z0, mackey_z1;
	ZKP->verifymsg_ciphertext_relin(NumFields-1, mackey_d0, mackey_d1, mackey_d2, prg_seed, length_seed, context, parms, rlk, proofs_relin_1, proofs_mod, vpi, mackey_z0, mackey_z1);

	// verify "ckks.rorate" 
	for (int offset = 0; offset < log2(featureNum); offset++) {
		vector<zz_pE*> mackey_temp0, mackey_temp1;
		ZKP->verifymsg_ciphertext_rotate(NumFields-1, mackey_z0, mackey_z1, int(pow(2, offset)), prg_seed, length_seed, context, parms, gal_keys, proofs_rotate_1[offset], proofs_mod, vpi, mackey_temp0, mackey_temp1);
		ZKP->verifymsg_ciphertext_add_inline(NumFields-1, mackey_temp0, mackey_temp1, mackey_z0, mackey_z1);
	}
	// verify "ckks.rescale" on z0_auth, z1_auth
	vector<zz_pE*> mackey_z0_depth1, mackey_z1_depth1;
	ZKP->verifymsg_ciphertext_modswitch(ms_fields_1, NumFields-1, mackey_z0, mackey_z1, context, parms, prg_seed, length_seed, proofs_ms[0], proofs_mod, vpi, mackey_z0_depth1, mackey_z1_depth1);
	
	// verify "ckks.multiply_plain" on z0_depth1, z1_depth1 and pdata_one_coeff_1
	vector<zz_pE*> mackey_zmul0_coeff1_depth1, mackey_zmul1_coeff1_depth1;
	mackey_zmul0_coeff1_depth1.resize(NumFields-2);
	mackey_zmul1_coeff1_depth1.resize(NumFields-2);
	for(int i = 0; i < NumFields-2; ++i){
		mackey_zmul0_coeff1_depth1[i] = new zz_pE[N];
		mackey_zmul1_coeff1_depth1[i] = new zz_pE[N];
	}
	ZKP->verifymsg_ciphertext_mult_plain(NumFields-2, mackey_z0_depth1, mackey_z1_depth1, pdata_one_coeff_1, mackey_zmul0_coeff1_depth1, mackey_zmul1_coeff1_depth1);
	// verify "ckks.rescale" on zmul0_coeff1_depth1, zmul1_coeff1_depth1
	vector<zz_pE*> mackey_zmul0_coeff1_depth2, mackey_zmul1_coeff1_depth2;
	ZKP->verifymsg_ciphertext_modswitch(ms_fields_2, NumFields-2, mackey_zmul0_coeff1_depth1, mackey_zmul1_coeff1_depth1, context, parms, prg_seed, length_seed, proofs_ms[1], proofs_mod, vpi, 
			mackey_zmul0_coeff1_depth2, mackey_zmul1_coeff1_depth2);
	
	// verify "ckks.multiply_plain" on z0_depth1, z1_depth1 and pdata_one_coeff_3
	vector<zz_pE*> mackey_zmul0_coeff3_depth1, mackey_zmul1_coeff3_depth1;
	mackey_zmul0_coeff3_depth1.resize(NumFields-2);
	mackey_zmul1_coeff3_depth1.resize(NumFields-2);
	for(int i = 0; i < NumFields-2; ++i){
		mackey_zmul0_coeff3_depth1[i] = new zz_pE[N];
		mackey_zmul1_coeff3_depth1[i] = new zz_pE[N];
	}
	ZKP->verifymsg_ciphertext_mult_plain(NumFields-2, mackey_z0_depth1, mackey_z1_depth1, pdata_one_coeff_3, mackey_zmul0_coeff3_depth1, mackey_zmul1_coeff3_depth1);
	// verify "ckks.rescale" on zmul0_coeff3_depth1, zmul1_coeff3_depth1
	vector<zz_pE*> mackey_zmul0_coeff3_depth2, mackey_zmul1_coeff3_depth2;
	ZKP->verifymsg_ciphertext_modswitch(ms_fields_2, NumFields-2, mackey_zmul0_coeff3_depth1, mackey_zmul1_coeff3_depth1, context, parms, prg_seed, length_seed, proofs_ms[2], proofs_mod, vpi, 
			mackey_zmul0_coeff3_depth2, mackey_zmul1_coeff3_depth2);
	
	// verify "ckks.multiply_plain" on z0_depth1, z1_depth1 and pdata_one (update z0_depth1, z1_depth1)
	ZKP->verifymsg_ciphertext_mult_plain(NumFields-2, mackey_z0_depth1, mackey_z1_depth1, pdata_one, mackey_z0_depth1, mackey_z1_depth1);
	// verify "ckks.rescale" on z0_depth1, z1_depth1
	vector<zz_pE*> mackey_z0_depth2, mackey_z1_depth2;
	ZKP->verifymsg_ciphertext_modswitch(ms_fields_2, NumFields-2, mackey_z0_depth1, mackey_z1_depth1, context, parms, prg_seed, length_seed, proofs_ms[3], proofs_mod, vpi, 
			mackey_z0_depth2, mackey_z1_depth2);

	// verify sigmoid
	// verify "ckks.rescale" on z0_depth2, z1_depth2
	vector<zz_pE*> mackey_z0_depth3, mackey_z1_depth3;
	ZKP->verifymsg_ciphertext_modswitch(ms_fields_3, NumFields-3, mackey_z0_depth2, mackey_z1_depth2, context, parms, prg_seed, length_seed, proofs_ms[4], proofs_mod, vpi, 
			mackey_z0_depth3, mackey_z1_depth3);
	// verify "ckks.square" on z0_depth3, z1_depth3
	vector<zz_pE*> mackey_d0_z2, mackey_d1_z2, mackey_d2_z2;
	ZKP->verifymsg_ciphertext_mult(NumFields-4, mackey_z0_depth3, mackey_z1_depth3, mackey_z0_depth3, mackey_z1_depth3, prg_seed, length_seed, proofs_mult_2, vpi,
				mackey_d0_z2, mackey_d1_z2, mackey_d2_z2);
	// verify "ckks.relin" on d0_z2, d1_z2, d2_z2
	vector<zz_pE*> mackey_zsquare0, mackey_zsquare1;
	ZKP->verifymsg_ciphertext_relin(NumFields-4, mackey_d0_z2, mackey_d1_z2, mackey_d2_z2, prg_seed, length_seed, context, parms, rlk, proofs_relin_2, proofs_mod, vpi, mackey_zsquare0, mackey_zsquare1);
	// verify "ckks.rescale" on zsquare0_auth, zsquare1_auth
	vector<zz_pE*> mackey_zsquare0_depth4, mackey_zsquare1_depth4;
	ZKP->verifymsg_ciphertext_modswitch(ms_fields_4, NumFields-4, mackey_zsquare0, mackey_zsquare1, context, parms, prg_seed, length_seed, proofs_ms[5], proofs_mod, vpi, 
			mackey_zsquare0_depth4, mackey_zsquare1_depth4);
	// verify "ckks.mod_switch_drop" on zmul0_coeff3_depth2, zmul1_coeff3_depth2 to depth3
	ZKP->verifymsg_ciphertext_modswitch_drop_inline(NumFields-3, 1, mackey_zmul0_coeff3_depth2, mackey_zmul1_coeff3_depth2);
	// verify "ckks.rescale" on zmul0_coeff3_depth2, zmul1_coeff3_depth2
	vector<zz_pE*> mackey_zmul0_coeff3_depth4, mackey_zmul1_coeff3_depth4;
	ZKP->verifymsg_ciphertext_modswitch(ms_fields_4, NumFields-4, mackey_zmul0_coeff3_depth2, mackey_zmul1_coeff3_depth2, context, parms, prg_seed, length_seed, proofs_ms[6], proofs_mod, vpi, 
			mackey_zmul0_coeff3_depth4, mackey_zmul1_coeff3_depth4);

	// verify "ckks.multipy" on zmul0_coeff3_depth4, zmul1_coeff3_depth4 and zsquare0_depth4, zsquare1_depth4
	vector<zz_pE*> mackey_d0_z3, mackey_d1_z3, mackey_d2_z3;
	ZKP->verifymsg_ciphertext_mult(NumFields-5, mackey_zmul0_coeff3_depth4, mackey_zmul1_coeff3_depth4, mackey_zsquare0_depth4, mackey_zsquare1_depth4, prg_seed, length_seed, proofs_mult_3, vpi,
				mackey_d0_z3, mackey_d1_z3, mackey_d2_z3);
	// verify "ckks.relin" on d0_z3, d1_z3, d2_z3
	vector<zz_pE*> mackey_ztriple0_depth4, mackey_ztriple1_depth4;
	ZKP->verifymsg_ciphertext_relin(NumFields-5, mackey_d0_z3, mackey_d1_z3, mackey_d2_z3, prg_seed, length_seed, context, parms, rlk, proofs_relin_3, proofs_mod, vpi, mackey_ztriple0_depth4, mackey_ztriple1_depth4);
	// verify "ckks.add_plain" on zmul0_coeff1_depth2, zmul1_coeff1_depth2
	ZKP->verifymsg_ciphertext_add_plain_inline(NumFields-3, pdata_half, mackey_zmul0_coeff1_depth2);
	// verify "ckks.modswitch_drop" on zmul0_coeff1_depth2, zmul1_coeff1_depth2 until it reaches depth4
	vector<zz_pE*> &mackey_zmul0_coeff1_depth4 = mackey_zmul0_coeff1_depth2, &mackey_zmul1_coeff1_depth4 = mackey_zmul1_coeff1_depth2;
	ZKP->verifymsg_ciphertext_modswitch_drop_inline(NumFields-3, 2, mackey_zmul0_coeff1_depth4, mackey_zmul1_coeff1_depth4);
	// verify "ckks.add" on zmul0_coeff1_depth4, zmul1_coeff1_depth4 and ztriple0_depth4, ztriple1_depth4
	ZKP->verifymsg_ciphertext_add_inline(NumFields-5, mackey_zmul0_coeff1_depth4, mackey_zmul1_coeff1_depth4, mackey_ztriple0_depth4, mackey_ztriple1_depth4);

	// verify "ckks.rotate"
	for (int offset = 0; offset < log2(featureNum); offset++) {
		vector<zz_pE*> mackey_temp0, mackey_temp1;
		ZKP->verifymsg_ciphertext_rotate(NumFields-5, mackey_ztriple0_depth4, mackey_ztriple1_depth4, int(0 - pow(2, offset)),prg_seed, length_seed, context, parms, gal_keys, proofs_rotate_2[offset], 
				proofs_mod, vpi, mackey_temp0, mackey_temp1);
		ZKP->verifymsg_ciphertext_add_inline(NumFields-5, mackey_temp0, mackey_temp1,  mackey_ztriple0_depth4, mackey_ztriple1_depth4);
	}

	// verify "ckks.multiply_plain" on neglabels0_auth, neglabels1_auth and plain_last_Coeff (update neglabels0_auth, neglabels1_auth)
	ZKP->verifymsg_ciphertext_mult_plain(NumFields-1, mackey_neglabels0, mackey_neglabels1, pdata_last_coeff, mackey_neglabels0, mackey_neglabels1);
	// verify "ckks.rescale" on neglabels0_auth, neglabels1_auth
	vector<zz_pE*> mackey_neglabels0_depth1, mackey_neglabels1_depth1;
	ZKP->verifymsg_ciphertext_modswitch(ms_fields_1, NumFields-1, mackey_neglabels0, mackey_neglabels1, context, parms, prg_seed, length_seed, proofs_ms[7], proofs_mod, vpi, 
			mackey_neglabels0_depth1, mackey_neglabels1_depth1);


	// verify "ckks.modswitch_drop" on neglabels0_depth1, neglabels1_depth1 until reaches depth4
	vector<zz_pE*> &mackey_neglabels0_depth4 = mackey_neglabels0_depth1, &mackey_neglabels1_depth4 = mackey_neglabels1_depth1;
	ZKP->verifymsg_ciphertext_modswitch_drop_inline(NumFields-2, 3, mackey_neglabels0_depth4, mackey_neglabels1_depth4);
	// verify "ckks.add" on ztriple0_depth4, ztriple1_depth4 and neglabels0_depth4, neglabels1_depth4
	ZKP->verifymsg_ciphertext_add_inline(NumFields-5, mackey_neglabels0_depth4, mackey_neglabels1_depth4, mackey_ztriple0_depth4, mackey_ztriple1_depth4);

	// verify "ckks.rescale" on ztriple0_depth4, ztriple1_depth4
	vector<zz_pE*> mackey_z0_depth5, mackey_z1_depth5;
	ZKP->verifymsg_ciphertext_modswitch(ms_fields_5, NumFields-5,  mackey_ztriple0_depth4, mackey_ztriple1_depth4, context, parms, prg_seed, length_seed, proofs_ms[8], proofs_mod, vpi, 
			mackey_z0_depth5, mackey_z1_depth5);
	
	// verify "ckks.modswitch_drop" on features0_auth, features1_auth until reaches depth5
	vector<zz_pE*> &mackey_features0_depth5 = mackey_features0, &mackey_features1_depth5 = mackey_features1;
	ZKP->verifymsg_ciphertext_modswitch_drop_inline(NumFields-1, 5, mackey_features0_depth5, mackey_features1_depth5);


	// verify "ckks.multiply" on z0_depth5, z1_depth5 and features0_depth5, features_depth5
	vector<zz_pE*> mackey_d0_z_mul_feat, mackey_d1_z_mul_feat, mackey_d2_z_mul_feat;
	ZKP->verifymsg_ciphertext_mult(NumFields-6, mackey_z0_depth5, mackey_z1_depth5, mackey_features0_depth5, mackey_features1_depth5, prg_seed, length_seed, proofs_mult_4, vpi,
				mackey_d0_z_mul_feat, mackey_d1_z_mul_feat, mackey_d2_z_mul_feat);
	// verify "ckks.relin" on d0_z_mul_feat, d1_z_mul_feat, d2_z_mul_feat
	vector<zz_pE*> mackey_z_mul_feat0_depth5, mackey_z_mul_feat1_depth5;
	ZKP->verifymsg_ciphertext_relin(NumFields-6, mackey_d0_z_mul_feat, mackey_d1_z_mul_feat, mackey_d2_z_mul_feat, prg_seed, length_seed, context, parms, rlk, 
			proofs_relin_4, proofs_mod, vpi, mackey_z_mul_feat0_depth5, mackey_z_mul_feat1_depth5);

	// verify "ckks.rotate"
	for (int offset = log2(featureNum + 1), i = 0; i < log2(batchSize); i++) {
		vector<zz_pE*> mackey_temp0, mackey_temp1;
		ZKP->verifymsg_ciphertext_rotate(NumFields-6, mackey_z_mul_feat0_depth5, mackey_z_mul_feat1_depth5, int(pow(2, offset + i)),prg_seed, length_seed, context, parms, gal_keys, proofs_rotate_3[i], 
				proofs_mod, vpi, mackey_temp0, mackey_temp1);
		ZKP->verifymsg_ciphertext_add_inline(NumFields-6, mackey_temp0, mackey_temp1, mackey_z_mul_feat0_depth5, mackey_z_mul_feat1_depth5);
	}

	// verify "ckks.rescale" on z_mul_feat0_depth5, z_mul_feat1_depth5
	vector<zz_pE*> mackey_z0_depth6, mackey_z1_depth6;
	ZKP->verifymsg_ciphertext_modswitch(ms_fields_6, NumFields-6, mackey_z_mul_feat0_depth5, mackey_z_mul_feat1_depth5, context, parms, prg_seed, length_seed, proofs_ms[9], proofs_mod, vpi, 
			mackey_z0_depth6, mackey_z1_depth6);

	// verify "ckks.rescale" on weight0_auth, weight1_auth to depth1
	vector<zz_pE*> mackey_weight0_depth6, mackey_weight1_depth6;
	ZKP->verifymsg_ciphertext_modswitch(ms_fields_1, NumFields-1, mackey_weight0, mackey_weight1, context, parms, prg_seed, length_seed, proofs_ms[10], proofs_mod, vpi, 
			mackey_weight0_depth6, mackey_weight1_depth6);
	// verify "ckks.modswitch_drop" to reach depth6
	ZKP->verifymsg_ciphertext_modswitch_drop_inline(NumFields-2, 6, mackey_weight0_depth6, mackey_weight1_depth6);

	// verify "ckks.add" on weight0_depth6, weight1_depth6 and z0_depth6, z1_depth6
	ZKP->verifymsg_ciphertext_add_inline(NumFields-7, mackey_z0_depth6, mackey_z1_depth6, mackey_weight0_depth6, mackey_weight1_depth6);

	// check proofs
    ZKP->check_merged_proof(vpi, pi);

    double verifier_time = time_from(start);
	verifier_time += fs_time;
    cout << "verifier time: " << verifier_time/1000.0 << " ms\n";
	

	// the following codes are for debug
	if(!ZKP->check_computed_results(NumFields-7, results0, weight0_depth6))
        cout << "weight0_depth6 is not correctly computed!\n";
    if(!ZKP->check_computed_results(NumFields-7, results1, weight1_depth6))
        cout << "weight1_depth6 is not correctly computed!\n";
	for(int i = 0; i < NumFields-7; ++i){
		int pos = i+1;
		ZKP->SwitchMod(pos);
		if(!ZKP->check_sVOLE(pos, weight0_depth6[i], mactag_weight0_depth6[i], mackey_weight0_depth6[i], N)){
			cout << "VOLE for weight0_depth6 fails at Field[" << pos << "]\n";
		}
		if(!ZKP->check_sVOLE(pos, weight1_depth6[i], mactag_weight1_depth6[i], mackey_weight1_depth6[i], N)){
			cout << "VOLE for weight1_depth6 fails at Field[" << pos << "]\n";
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


template<typename T>
void print_vector(vector<T> vec, size_t print_size, int precision){
	/*
	Save the formatting information for std::cout.
	*/
	ios old_fmt(nullptr);
	old_fmt.copyfmt(cout);
	size_t slot_count = vec.size();
	cout << fixed << setprecision(precision) << endl;
	if (slot_count <= 2 * print_size)
	{
		cout << "    [";
		for (size_t i = 0; i < slot_count; i++)
		{
			cout << " " << vec[i] << ((i != slot_count - 1) ? "," : " ]\n");
		}
	}
	else
	{
		vec.resize(max(vec.size(), 2 * print_size));
		cout << "    [";
		for (size_t i = 0; i < print_size; i++)
		{
			cout << " " << vec[i] << ",";
		}
		if (vec.size() > 2 * print_size)
		{
			cout << " ...,";
		}
		for (size_t i = slot_count - print_size; i < slot_count; i++)
		{
			cout << " " << vec[i] << ((i != slot_count - 1) ? "," : " ]\n");
		}
	}
	cout << endl;
	/*
	Restore the old std::cout formatting.
	*/
	cout.copyfmt(old_fmt);
}

template <class Type>
Type string2Num(const string str) {
	istringstream iss(str);
	Type num;
	iss >> num;
	return num;
}

void generateConstMatrix(CKKSEncoder & encoder, Plaintext & ret, int slot_count, int featureNum, double scale, double val) {
	vector<double> v;
	v.reserve(slot_count);
	for (int i = 0; i < slot_count; i++)
	{
		if (i%featureNum == 0) {
			v.push_back(val);
		}
		else {
			v.push_back(0);
		}
	}
	encoder.encode(v, scale, ret);
}

void generateConstMatrix(CKKSEncoder & encoder, Plaintext & ret, parms_id_type paraid, int slot_count, int featureNum, double scale, double val){
	vector<double> v;
	v.reserve(slot_count);
	for (int i = 0; i < slot_count; i++)
	{
		if (i%featureNum == 0) {
			v.push_back(val);
		}
		else {
			v.push_back(0);
		}
	}
	encoder.encode(v, paraid, scale, ret);
}

void generateEncryptedBatch(ifstream& fin, CKKSEncoder& encoder, Encryptor& encryptor, double scale, double scale2, int featureNum, int batchSize,
	Ciphertext& encrypted_features, Ciphertext &encrypted_labels) {

	vector<double> features;
	features.reserve(featureNum*batchSize);
	vector<double> labels;
	labels.reserve(featureNum*batchSize);
	string value;
	for (int i = 0; i < batchSize; i++)
	{
		//first feature is const feature
		features.push_back(1);
		for (int j = 0; j < featureNum - 1; j++)
		{
			getline(fin, value, ',');
			features.push_back(string2Num<double>(value));
		}
		getline(fin, value, '\n');
		for (int j = 0; j < featureNum; j++)
		{
			labels.push_back(0 - string2Num<double>(value));
		}
	}
	Plaintext plain_features;
	encoder.encode(features, scale, plain_features);
	encryptor.encrypt(plain_features, encrypted_features);

	Plaintext plain_labels;
	encoder.encode(labels, scale2, plain_labels);
	encryptor.encrypt(plain_labels, encrypted_labels);
}