#pragma once

#include "emp-tool/emp-tool.h"
#include "auxproofs.h"
#include <cstdint>
#include <cstring>
#include <NTL/vec_vec_lzz_pE.h>
#include <NTL/lzz_pXFactoring.h>
#include <NTL/lzz_pX.h>
#include "seal/seal.h"

using namespace std;
using namespace emp;
using namespace NTL;
using namespace seal;

const static int MaxNumFields = 20;

// the following is used to compute two's complement
vector<bool> getTwoComplement(long num, int bits){
	assert((bits > 0) and (bits < 64));
	
	vector<bool> result;

    if (num < 0) {
        long twos_complement = ~(-num) + 1;
		result.push_back(twos_complement & 1);
        for (int i = bits-2; i >= 0; i--) {
			twos_complement = twos_complement >> 1;
            result.push_back(twos_complement & 1);
        }
    } else {
		result.push_back(num & 1);
        for (int i = bits-2; i >= 0; i--) {
			num = num >> 1;
            result.push_back(num & 1);
        }
    }

    return result;
}

/*
    Only works RNS representations with each Z_{qi}[X] / f(X) with qi < 2^60 and qi is a prime
*/

class volezk{ public:

	chrono::nanoseconds t_d = chrono::nanoseconds(0);
	int t_c = 0;

	// FHE parameter
	int scheme_id; // 0 for CKKS, 1 for BGV
	int N;
	int N_bitcount;
	int NumFields;
	long * Fields; // For CKKS : Fields[0] would be the scaling field, Field[1,...,NumFields-1] would be the modolus field 
					// For BGV: Fields[0] would be the scaling field, Field[1,...,NumFields-2] would be the modolus field of ciphertext, Field[NumFields-1] would be the modulus field of plain_modulus
	long * omega; 
	int * Fields_bitcount;
	

	// record Mod time
	double mod_time_prover = 0;
	double mod_time_verifier = 0;

	// security parameter
	int csp = 128;
	int ssp = 40;

	
	// extension fields via NTL library
	zz_pX f[MaxNumFields];
	zz_pContext * pc[MaxNumFields];
	zz_pEContext * pec[MaxNumFields];

	// random VOLE
	int * ExtDegree;
	int * NumRVOLE;
	vec_zz_p value_RVOLE[MaxNumFields];
	zz_pE Delta[MaxNumFields];
	vec_zz_pE MacTag_RVOLE[MaxNumFields];
	vec_zz_pE MacKey_RVOLE[MaxNumFields];
	int RVOLEconsumed_prove[MaxNumFields];
	int RVOLEconsumed_verify[MaxNumFields];

	long NumRVOLE_binary;
	block Delta_binary;
	vector<bool> value_RVOLE_binary;
	vector<block> MacTag_RVOLE_binary;
	vector<block> MacKey_RVOLE_binary;
	long RVOLEconsumed_binary_prove = 0;
	long RVOLEconsumed_binary_verify = 0;


	// random VOLE for multiplication mask
	zz_pE value_mask[MaxNumFields];
	zz_pE MacKey_mask[MaxNumFields];
	zz_pE MacTag_mask[MaxNumFields];

	block * value_mask_binary;
	block * MacTag_mask_binary;
	block * MacKey_mask_binary;
	GaloisFieldPacking pack;


	// preprocessing for EQT of NTT
	vec_zz_p NTTpoints[MaxNumFields]; // omega^1, omega^3, ..., omega^{2N-1}
	zz_p HelperPoint[MaxNumFields]; // omega^{2N-4}
	vec_zz_p PreLagCoe[MaxNumFields]; // Precomputed part of Lagrangian coefficients

	// #operations
	long num_ks = 0, num_ms = 0, num_mod = 0, num_ntt = 0;

	// preprocessing for EQT for MOD
	vector<int> pos_mod;
	vector<vector<int>> fieldindex_mod;
	friend struct T_rand;
	struct T_rand{
    	int posindex;
    	vector<int> fieldindex;
    	int num_fields;
		
		vec_zz_p t[MaxNumFields];
		vec_zz_pE mactag_t[MaxNumFields];
		vec_zz_pE mackey_t[MaxNumFields];
		vector<vector<bool>> bits_t_pos; // N vectors of decompostion bits of t_pos
		vector<vector<block>> mactag_bits_t_pos; // N vectors of the mactags of decompostion bits of t_pos
		vector<vector<block>> mackey_bits_t_pos; // N vectors of the mackeys of decompostion bits of t_pos
		
		vector<bool> r_bool;
		vector<block> mactag_r_bool;
		vector<block> mackey_r_bool;
		vec_zz_p r_arith[MaxNumFields];
		vec_zz_pE mactag_r_arith[MaxNumFields];
		vec_zz_pE mackey_r_arith[MaxNumFields];
		vec_zz_p s[MaxNumFields];
		vec_zz_pE mactag_s[MaxNumFields];
		vec_zz_pE mackey_s[MaxNumFields];


		void init(int posindex, vector<int>& fieldindex, int num_fields, int N, int size_t_pos){
			posindex = posindex;
			fieldindex = fieldindex;
			num_fields = num_fields;

			for(int i = 0; i < num_fields; i++){
				int j = fieldindex[i];
				t[j].SetLength(N);
				mactag_t[j].SetLength(N);
				mackey_t[j].SetLength(N);

				r_arith[j].SetLength(N);
				mactag_r_arith[j].SetLength(N);
				mackey_r_arith[j].SetLength(N);
				s[j].SetLength(N);
				mactag_s[j].SetLength(N);
				mackey_s[j].SetLength(N);
			}

			bits_t_pos.resize(N);
			mactag_bits_t_pos.resize(N);
			mackey_bits_t_pos.resize(N);
			r_bool.resize(N);
			mactag_r_bool.resize(N);
			mackey_r_bool.resize(N);

			for(int i = 0; i < N; ++i){
				bits_t_pos[i].resize(size_t_pos);
				mactag_bits_t_pos[i].resize(size_t_pos);
				mackey_bits_t_pos[i].resize(size_t_pos);

			}
		}
	};
	vector<T_rand> tuples;
	int times_mod;
	int consumed_point_mod_prove = 0;
	int consumed_point_mod_verify = 0;

	int CurPos; // record the current index of pc/pec

	uint64_t* bit_reverse_table;
	vec_vec_zz_p inverse_field; // inverse_field[i][j]: Fields[i]^{-1} mod Fields[j] if i != j, 0 if i == j

	bool nttflag = false;
	int ntt_num_rep[MaxNumFields]; // denote the number of repetition for EQTNTT
	vec_vec_zz_p chi_vec[MaxNumFields];
	vec_vec_zz_p LagCoe_vec[MaxNumFields];

	vector<vector<uint32_t>> permutation_table;
	vector<bool> permutation_flag;

	volezk(int n, int num_fields, long * primefields, long* _omega, int * degree, int id = 0){
		
		N = n;
		NumFields = num_fields;
		scheme_id = id;

		assert(NumFields <= MaxNumFields);

		bit_reverse_table = new uint64_t[N];
		compute_bit_reversed_table(N);

		N_bitcount = (int)(log2(n));
		permutation_flag.resize(N);
		permutation_table.resize(N);

		value_mask_binary = new block[1];
		MacKey_mask_binary = new block[1];
		MacTag_mask_binary = new block[1];

		NumRVOLE = new int[NumFields];
		Fields = new long[NumFields];
		Fields_bitcount = new int[NumFields];
		omega = new long[NumFields];
		ExtDegree = new int[NumFields];
		inverse_field.SetLength(NumFields);
		for(int i=0; i < NumFields; i++){
			// assign Field, ExtDegree, and omega
			Fields[i] = primefields[i];
			ExtDegree[i] = degree[i];
			omega[i] = _omega[i];	
			Fields_bitcount[i] = int(log2(Fields[i]))+1;

			// assign the modulus to fields and extension fields
			pc[i] = new zz_pContext(Fields[i]);
			pc[i]->restore();
			BuildIrred(f[i], ExtDegree[i]);
			pec[i] = new zz_pEContext(f[i]);
			pec[i]->restore();
			CurPos = i;

			RVOLEconsumed_prove[i] = 0;
			RVOLEconsumed_verify[i] = 0;


			NTTpoints[i].SetLength(N);
			PreLagCoe[i].SetLength(N);
			conv(NTTpoints[i][0], omega[i]);
		}

		// assign inverse_field
		for(int i = 0; i < NumFields; ++i){
			inverse_field[i].SetLength(NumFields);
			uint64_t field_to_inverse = static_cast<uint64_t>(Fields[i]);
			uint64_t field_to_mod, result;
			for(int j = 0; j < NumFields; ++j){
				SwitchMod(j);
				if(i == j){
					inverse_field[i][j] = 0;
				}
				else{
					field_to_mod = static_cast<uint64_t>(Fields[j]);
					if(seal::util::try_invert_uint_mod(field_to_inverse, field_to_mod, result)){
						conv(inverse_field[i][j], result);
					}
					else{
						cout << "Invalid RNS bases!\n";
					}
				}

			}
		}

	}
	~volezk(){
		delete[] NumRVOLE;
		delete[] Fields;
		delete[] ExtDegree;
		delete[] bit_reverse_table;
		for(int i=0; i < NumFields; i++){
			delete pc[i];
			delete pec[i];
		}
	}

	void trusted_dealer_for_rvole(int* num = nullptr, long num_binary = 800000000){
		// dealing with binary field
		PRG prg;
		block* temp_block = new block[1];
		prg.random_block(temp_block,1);
		Delta_binary = temp_block[0];

		NumRVOLE_binary = num_binary;
		bool* temp_bool = new bool[NumRVOLE_binary];
		long block_size = 5000000;
		long num_block = num_binary/block_size;
		long num_left = num_binary - num_block * block_size;
		for(long i = 0; i < num_block; ++i){
			prg.random_bool(temp_bool + i*block_size, block_size);
		}
		prg.random_bool(temp_bool + num_block*block_size, num_left);
		
		value_RVOLE_binary.resize(NumRVOLE_binary);
		MacTag_RVOLE_binary.resize(NumRVOLE_binary);
		MacKey_RVOLE_binary.resize(NumRVOLE_binary);
		for(long j = 0; j < NumRVOLE_binary; ++j){
			value_RVOLE_binary[j] = temp_bool[j];

			prg.random_block(temp_block,1);
			MacKey_RVOLE_binary[j] = temp_block[0];

			if(value_RVOLE_binary[j]){
				MacTag_RVOLE_binary[j] = MacKey_RVOLE_binary[j] ^ Delta_binary;
			}
			else{
				MacTag_RVOLE_binary[j] = MacKey_RVOLE_binary[j];
			}
		}

		
		delete temp_bool;
		

		for(int i = 0; i < NumFields; ++i){
			SwitchMod(i);

			// assign NumRVOLE (temporarily set all numbers as 500*N)
			if(num != nullptr){
				NumRVOLE[i] = num[i];
			}
			else{
				NumRVOLE[i] = 1000*N;
			}

			// initialize the length of RVOLE instances
			value_RVOLE[i].SetLength(NumRVOLE[i]);
			MacTag_RVOLE[i].SetLength(NumRVOLE[i]);
			MacKey_RVOLE[i].SetLength(NumRVOLE[i]);

			// generate random Delta
			random(Delta[i]);

			// generate the RVOLE instances
			// generate random value
			random(value_RVOLE[i], NumRVOLE[i]);

			// generate random MacKey
			random(MacKey_RVOLE[i], NumRVOLE[i]);

			// compute MacTag
			for(int j=0; j < NumRVOLE[i]; ++j){
				MacTag_RVOLE[i][j] = MacKey_RVOLE[i][j] - value_RVOLE[i][j]*Delta[i];
			}	
		}
	}

	void preprocessing_other_than_rvole(){
		// dealing with the binary field
		// generate VOLE for multiplication mask 
		block * ope_data_prover = new block[128];
		block * ope_data_verifier = new block[128];
		bool * ope_bool = new bool[128]; 
		for(int i = 0; i < 128; ++i){
			ope_bool[i] = value_RVOLE_binary[i];
			ope_data_prover[i] = MacTag_RVOLE_binary[i];
			ope_data_verifier[i] = MacKey_RVOLE_binary[i];
		}
		RVOLEconsumed_binary_prove = 128;
		RVOLEconsumed_binary_verify = 128;
		uint64_t ch[2];
		for(int j = 0; j < 2; ++j){
			if (ope_bool[64*j+63])
				ch[j] = 1;
			else
				ch[j] = 0;

			for(int k = 62; k >= 0; k--){
				ch[j] <<= 1;
				if(ope_bool[64*j + k])
					ch[j]++;
			}
		}
		value_mask_binary[0] = makeBlock(ch[1], ch[0]);
		pack.packing(MacTag_mask_binary, ope_data_prover);
		pack.packing(MacKey_mask_binary, ope_data_verifier);


		for(int i=0; i < NumFields; i++){
			// switch to the modulus qi
			SwitchMod(i);

			// generate VOLE for multiplication mask
			vec_zz_p tmp_vole;
			tmp_vole.SetLength(ExtDegree[i]);
			zz_pE tmp_pe;
			for(int j = 0; j < ExtDegree[i]; ++j){
				tmp_vole[j] = value_RVOLE[i][j];
				auto cur_mac_tag_f = MacTag_RVOLE[i][j]._zz_pE__rep;
				auto cur_mac_key_f = MacKey_RVOLE[i][j]._zz_pE__rep; 
				zz_pX poly;
				SetCoeff(poly, j);
				mul(cur_mac_tag_f, cur_mac_tag_f, poly);
				mul(cur_mac_key_f, cur_mac_key_f, poly);
				conv(tmp_pe, cur_mac_tag_f);
				add(MacTag_mask[i], MacTag_mask[i], tmp_pe);
				conv(tmp_pe, cur_mac_key_f);
				add(MacKey_mask[i], MacKey_mask[i], tmp_pe);
			}
			zz_pX tmp_f;
			tmp_f.SetLength(ExtDegree[i]);
			tmp_f.rep = tmp_vole;
			conv(value_mask[i], tmp_f);
			RVOLEconsumed_prove[i] += ExtDegree[i];
			RVOLEconsumed_verify[i] += ExtDegree[i];	

			// generate the preprocessing values for EQT of NTT operations
			if(scheme_id == 1 and i == NumFields-1){ // in BGV, EQT for NTT over plain modulus is not needed
				continue;
			} 
			
			zz_p omegasqr;
			sqr(omegasqr, NTTpoints[i][0]);
			for(int j = 1; j < N; ++j){
				mul(NTTpoints[i][j], NTTpoints[i][j-1], omegasqr);
			}
			mul(HelperPoint[i], NTTpoints[i][0], NTTpoints[i][N-3]); // compute omega^{2N-4}
			// compute PreLagCoe[i][0]
			zz_p temp;
			for(int j = 1; j < N; ++j){
				if (j == 1){
					sub(PreLagCoe[i][0], NTTpoints[i][0], NTTpoints[i][j]);
				}
				else{
					sub(temp, NTTpoints[i][0], NTTpoints[i][j]);
					mul(PreLagCoe[i][0], PreLagCoe[i][0], temp);
				}
			}
			// compute PreLagCoe[i][1],...,PreLagCoe[i][N-1] by the following equation:
			// For j \in {1,2,...,N-1}: LagCoe[i][j] = (omega^{2j+1} - omega^1)* omega^{2N-4} * LagCoe[i][j-1] * (omega^{2j-1} - omega^{2N-1})^{-1}
			for(int j = 1; j < N; ++j){
				sub(temp, NTTpoints[i][j], NTTpoints[i][0]);
				mul(temp, temp, HelperPoint[i]);
				mul(PreLagCoe[i][j], temp, PreLagCoe[i][j-1]);
				sub(temp, NTTpoints[i][j-1],NTTpoints[i][N-1]);
				inv(temp, temp);
				mul(PreLagCoe[i][j], PreLagCoe[i][j], temp);
			}
		}
	}

	void trusted_dealer_for_EQTMOD(int num_mod, vector<int>& posindex, vector<vector<int>>& fieldindex, vector<int>& num_fields){
		times_mod = num_mod;

		
		tuples.resize(times_mod);	
		PRG prg;
		block* temp_block = new block[1];
		bool* temp_bool = new bool[N];
		for(int i = 0; i < times_mod; ++i){
			int pos = posindex[i];
			int cur_pos = fieldindex[i][pos];
			assert(fieldindex[i].size() == num_fields[i]);
			tuples[i].init(pos, fieldindex[i], num_fields[i], N, Fields_bitcount[cur_pos]+1);
			SwitchMod(cur_pos);
			random(tuples[i].t[cur_pos], N); // sample random t[cur_pos]
			random(tuples[i].mackey_t[cur_pos], N); // sample random mackey of t[cur_pos]

			// bit-decomposition for t[cur_pos]
			for(int j = 0; j < N; ++j){
				long cur_t_pos = tuples[i].t[cur_pos][j].LoopHole();
				if(cur_t_pos < 0){
					cout << "cur_t_pos should not be negative!\n";
					return;
				}

				// bit-decomposition
				tuples[i].bits_t_pos[j] = getTwoComplement(cur_t_pos, Fields_bitcount[cur_pos]+1);
				
				for(int z = 0; z < Fields_bitcount[cur_pos]+1; ++z){
					prg.random_block(temp_block,1);
					tuples[i].mackey_bits_t_pos[j][z] = temp_block[0];
				}

			}

			// sample random bool vector
			prg.random_bool(temp_bool, N);
			for(int j = 0; j < N; ++j){
				tuples[i].r_bool[j] = temp_bool[j];
				prg.random_block(temp_block,1);
				tuples[i].mackey_r_bool[j] = temp_block[0];	
			}
			

			// compute t_i = t[pos] mod q_i 
			for(int j = 0; j < N; ++j){
				SwitchMod(cur_pos);
				long cur_t_pos = tuples[i].t[cur_pos][j].LoopHole();

				for(int k = 0; k < num_fields[i]; ++k){
					if(fieldindex[i][k] == cur_pos)
						continue;	

					int pos_new = fieldindex[i][k];
					SwitchMod(pos_new);
					conv(tuples[i].t[pos_new][j], cur_t_pos);
					random(tuples[i].mackey_t[pos_new][j]); // sample mackeys of t_i

					if(tuples[i].r_bool[j]){
						tuples[i].r_arith[pos_new][j] = 1L;
					}
					else{
						tuples[i].r_arith[pos_new][j] = 0L;
					}
					random(tuples[i].mackey_r_arith[pos_new][j]); // sample mackeys of r_i

					// compute s_i = (1-2r_i)^{-1} mod q_i
					tuples[i].s[pos_new][j] = inv(1-2*tuples[i].r_arith[pos_new][j]);
					random(tuples[i].mackey_s[pos_new][j]);
				}
			}
			
			// compute the corresponding mactags
			for(int j = 0; j < N; ++j){
				for(int k = 0; k < num_fields[i]; ++k){
					int pos_new = fieldindex[i][k];
					SwitchMod(pos_new);
					tuples[i].mactag_t[pos_new][j] = tuples[i].mackey_t[pos_new][j]- tuples[i].t[pos_new][j]*Delta[pos_new];

					if(pos_new == cur_pos){
						continue;
					}

					tuples[i].mactag_r_arith[pos_new][j] = tuples[i].mackey_r_arith[pos_new][j] - tuples[i].r_arith[pos_new][j]*Delta[pos_new];
					tuples[i].mactag_s[pos_new][j] = tuples[i].mackey_s[pos_new][j]-tuples[i].s[pos_new][j]*Delta[pos_new];
				}

				if(tuples[i].r_bool[j]){
					tuples[i].mactag_r_bool[j] = tuples[i].mackey_r_bool[j] ^ Delta_binary;
				}
				else{
					tuples[i].mactag_r_bool[j] = tuples[i].mackey_r_bool[j];
				}

				for(int k = 0; k < Fields_bitcount[cur_pos]+1; ++k){
					if(tuples[i].bits_t_pos[j][k]){
						tuples[i].mactag_bits_t_pos[j][k] = tuples[i].mackey_bits_t_pos[j][k] ^ Delta_binary;
					}
					else{
						tuples[i].mactag_bits_t_pos[j][k] = tuples[i].mackey_bits_t_pos[j][k];
					}
				}

			}
		}
		delete temp_block;
		delete temp_bool;
	}

	/***************************************************************

          				Basic Units of VOLE-ZK

	****************************************************************/

	// given pos, [x], [y] and [z], the prover computes the proofs (A0 and A1) that proves z = x*y over Fields[pos]; notice that, A0 and A1 are not masked!
	vec_zz_pE provemsg_mult_unmasked(int pos, const vec_zz_p& x, zz_pE* mactag_x, const vec_zz_p& y, zz_pE* mactag_y, zz_pE*& mactag_z, int length){
		//using namespace std::chrono;
		
		SwitchMod(pos);

		vec_zz_pE proofs;
		proofs.SetLength(2);

		zz_pE temp_A0, temp_A1, temp;

		// generate the random coefficient
		vec_zz_pE chi;
		random(chi, length);  

		for(int i = 0; i < length; i++){
			// compute A0
			mul(temp_A0, mactag_x[i], mactag_y[i]);
			
			// compute A1
			// temp_A1 = mactag_x[i] * y[i] + mactag_y[i] * x[i]
			mul(temp_A1, mactag_x[i], y[i]);
			mul(temp, mactag_y[i], x[i]);
			add(temp_A1, temp_A1, temp); 
			sub(temp_A1, temp_A1, mactag_z[i]);

			mul(temp_A0, temp_A0, chi[i]);
			mul(temp_A1, temp_A1, chi[i]);
			
			add(proofs[0], proofs[0], temp_A0);
			add(proofs[1], proofs[1], temp_A1);
		}

		return proofs;
	}

	// given pos, [x], [y], [z], the verifier computes the message B that is used to verify the proofs (A0,A1) over Fields[pos]; notice that, B is not masked!
	zz_pE verifymsg_mult_unmasked(int pos, zz_pE* mackey_x, zz_pE* mackey_y, zz_pE* mackey_z, int length){
		SwitchMod(pos);

		zz_pE B;
		clear(B);
		zz_pE temp0, temp1;
		vec_zz_pE chi;
		random(chi, length);  // generate the random coefficient
		for(int i = 0; i < length; ++i){
			// compute B
			mul(temp0, mackey_x[i], mackey_y[i]);
			mul(temp1, mackey_z[i], Delta[pos]);
			sub(temp0, temp0, temp1);
			
			mul(temp0, temp0, chi[i]);

			add(B, B, temp0);
		}

		return B;
	}

	// the followings are for the computation of a Boolean adder circuit
	// this circuit takes an anthenticated input in_priv and a public input in_pub as inputs
	// the size of in_priv/in_pub is denoted as length (including the sign bit)
	// LSB of in_priv/in_pub/out is pub at index 0, the sign bit is put at index length-1
	void provemsg_AdderCirc(int length, PRG& prg_coe, vector<bool>& in_priv, vector<block>& mactag_in_priv, vector<bool>& in_pub, bool& out, block& mactag_out, vector<bool>& mask_andgates, vector<block>& proofs_andgates){

		// the number of AND gates are length-1, but there are only length-2 AND gates need to be proven
		//mask_andgates.resize(length-2);
		assert(RVOLEconsumed_binary_prove + length-2 <= NumRVOLE_binary);

		// compute the XOR of each bit of in_priv and in_pub, the results are stored in out
		// only compute the sign bit of out to save time
		out = in_priv[length-1] ^ in_pub[length-1];
		mactag_out = mactag_in_priv[length-1];

		// NOTE: carry bits are private!
		// compute the carry bits of index 0

		bool carry_prev;
		block mactag_carry_prev;
		if(in_pub[0]){
			carry_prev = in_priv[0];
			mactag_carry_prev = mactag_in_priv[0];
		}
		else{
			carry_prev = false;
			mactag_carry_prev = zero_block;
		}
		
		
		block * chi = new block[length-1];
		prg_coe.random_block(chi, length-1);

		// compute the carry bits of index 1,..., length-2
		bool temp_priv, temp_pub, temp_and;
		block mactag_temp_priv, mactag_temp_pub;
		block temp_A0, temp_A1, temp_check;

		for(int i = 1; i < length-1; ++i){
			// compute temp_priv = in_priv[i] XOR carry[i-1]
			temp_priv = in_priv[i] ^ carry_prev;
			mactag_temp_priv = mactag_in_priv[i] ^ mactag_carry_prev;

			// compute temp_pub = in_pub[i] XOR carry[i-1]
			temp_pub = in_pub[i] ^ carry_prev;
			mactag_temp_pub = mactag_carry_prev; // mactag remains the same, but mackeys should be changed

			// compute temp_and = temp_priv AND temp_pub
			temp_and = temp_priv & temp_pub;
			// using random VOLEs over F2 to compute the mask_andgates
			mask_andgates.push_back(temp_and ^ value_RVOLE_binary[RVOLEconsumed_binary_prove]);
			temp_A1 = MacTag_RVOLE_binary[RVOLEconsumed_binary_prove++]; // mactag remains the same, but mackeys should be changed

			// compute carry[i]
			carry_prev = temp_and ^ carry_prev;
			mactag_carry_prev = temp_A1 ^ mactag_carry_prev;

			// compute the (unmasked) proofs for AND gates, and update proofs_andgates using Quicksliver
			gfmul(mactag_temp_priv, mactag_temp_pub, &temp_A0); 
			gfmul(temp_A0, chi[i-1], &temp_check);
			proofs_andgates[0] = proofs_andgates[0] ^ temp_check;
			
			if(temp_priv){
				temp_A1 = temp_A1 ^ mactag_temp_pub;
			}
			if(temp_pub){
				temp_A1 = temp_A1 ^ mactag_temp_priv;
			}
			gfmul(temp_A1, chi[i-1], &temp_check);
			proofs_andgates[1] = proofs_andgates[1] ^ temp_check;

		}

		// update the sign bit of output using carry bits
		out = out ^ carry_prev;
		mactag_out = mactag_out ^ mactag_carry_prev;
		
		delete chi;

	}

	void verifymsg_AdderCirc(int length, PRG& prg_coe, vector<block>& mackey_in_priv, vector<bool>& in_pub, block& mackey_out, vector<bool>& mask_andgates, block& proofs_andgates){

		// the number of AND gates are length-1, but there are only length-2 AND gates need to be verified
		assert(RVOLEconsumed_binary_verify + length-2 <= NumRVOLE_binary);
		
		// compute the mackeys of the XOR of each bit of in_priv and in_pub
		// the results are stored in out
		mackey_out = mackey_in_priv[length-1];
		if(in_pub[length-1]){
			mackey_out = mackey_out ^ Delta_binary;
		}

		// NOTE: carry bits are private!
		// compute the carry bits of index 0
		block mackey_carry;
		if(in_pub[0]){
			mackey_carry = mackey_in_priv[0];
		}
		else{
			mackey_carry = zero_block;
		}
		
		block * chi = new block[length-1];
		prg_coe.random_block(chi, length-1);


		// compute the carry bits of index 1,..., length-2
		for(int i = 1; i < length-1; ++i){
			// compute the mackeys of temp_priv = in_priv[i] XOR carry[i-1]
			block mackey_temp_priv = mackey_in_priv[i] ^ mackey_carry;

			// compute the mackeys of temp_pub = in_pub[i] XOR carry[i-1]
			block mackey_temp_pub = mackey_carry; 
			if(in_pub[i]){
				mackey_temp_pub = mackey_temp_pub ^ Delta_binary;
			}

			// using the mask_andgates to recover mackey_temp_and
			block mackey_temp_and = MacKey_RVOLE_binary[RVOLEconsumed_binary_verify];
			RVOLEconsumed_binary_verify++;
			if(mask_andgates[i-1]){
				mackey_temp_and = mackey_temp_and ^ Delta_binary;
			}

			// compute the proofs for AND gates and update proofs_andgates
			block temp_B, temp_check;
			gfmul(mackey_temp_priv, mackey_temp_pub, &temp_check); 
			temp_B = temp_check;
			gfmul(mackey_temp_and, Delta_binary, &temp_check);
			temp_B = temp_B ^ temp_check;
			
			gfmul(temp_B, chi[i-1], &temp_check);
			proofs_andgates  = proofs_andgates ^ temp_check;

			// compute the mackeys of carry[i]
			mackey_carry = mackey_temp_and ^ mackey_carry;

		}

		// update the sign bit of output using carry bits
		mackey_out = mackey_out ^ mackey_carry;
		
		delete chi;
	}


	// the followings are the fixed version of provemsg_EQTMOD
	// given a vector fieldindex of length m {i0, i1, ..., i_(m-1)} 
	// given [x_0] over Field[i0], ..., [x_{m-1}] over Field[i_(m-1)], a posindex in {0,1,...,m-1} 
	void provemsg_EQT_MOD(int * fieldindex, int m, int posindex, const vec_vec_zz_p& x, vector<zz_pE*>& mactag_x, int length, unsigned char * prg_seed, int length_seed, auxproofs_mod& aux_mod, proofs& pi){
		auto start = clock_start();
		int idx_mod = consumed_point_mod_prove;
		assert(idx_mod < times_mod);
		assert(length == N);
		int curindex = fieldindex[posindex];

		auto& proofs_delta_mult = aux_mod.proofs_delta_mult;
		auto& proofs_delta_andgates = aux_mod.proofs_delta_andgates;
		auto& open_mask_x_pos = aux_mod.open_mask_x_pos;
		auto& open_c = aux_mod.open_c;
		auto& open_mactag_mask_x_pos = aux_mod.open_mactag_mask_x_pos;
		auto& open_mactag_c = aux_mod.open_mactag_c;
		auto& open_mactag_h = aux_mod.open_mactag_h;
		auto& proofs_andgates = pi.proofs_andgates;

		num_mod++;

		SetSeed(prg_seed, length_seed);
		PRG prg;
		prg.reseed(&zero_block); // just for time estimation
		
		// compute mask_x_i = t_i + x_i for each i < m
		vec_zz_p mask_x[m];
		vec_zz_pE mactag_mask_x[m];
		for(int i = 0; i < m; ++i){
			int pos = fieldindex[i];
			SwitchMod(pos);

			if(i == posindex){
				open_mask_x_pos.SetLength(length);
				open_mactag_mask_x_pos.SetLength(length);
				for(int j = 0; j < length; ++j){
					add(open_mask_x_pos[j], x[i][j], tuples[idx_mod].t[pos][j]);
					add(open_mactag_mask_x_pos[j], mactag_x[i][j], tuples[idx_mod].mactag_t[pos][j]);
				}

				continue;
			}

			mask_x[i].SetLength(length);
			mactag_mask_x[i].SetLength(length);

			for(int j = 0; j < length; ++j){
				add(mask_x[i][j], x[i][j], tuples[idx_mod].t[pos][j]);
				add(mactag_mask_x[i][j], mactag_x[i][j], tuples[idx_mod].mactag_t[pos][j]);
			}
		}

		// get the two's complement of -mask_x[posindex]
		SwitchMod(curindex);
		vector<vector<bool>> bits_mask_x;
		bits_mask_x;
		int num_bits = Fields_bitcount[curindex] + 1;
		vector<long> value_mask_x;
		for(int j = 0; j < length; ++j){
			value_mask_x.push_back(open_mask_x_pos[j].LoopHole());
			
			bits_mask_x.push_back(getTwoComplement(-value_mask_x[j], num_bits));
		}

		proofs_delta_andgates.resize(length);
		//open_c.resize(length);
		//open_mactag_c.resize(length);
		for(int j = 0; j < length; ++j){
			
			// run an adder circuit to emulate comparison 
			bool out;
			block mactag_out;
			provemsg_AdderCirc(num_bits, prg, tuples[idx_mod].bits_t_pos[j], tuples[idx_mod].mactag_bits_t_pos[j], bits_mask_x[j], out, mactag_out,proofs_delta_andgates[j],proofs_andgates);

			// flip the sign bit
			out = out ^ true;
			// mactag remains the same, but mackeys should be changed

			// compute open_c = out XOR r
			open_c.push_back(out ^ tuples[idx_mod].r_bool[j]);
			open_mactag_c.push_back(mactag_out ^ tuples[idx_mod].mactag_r_bool[j]);
		}

		vec_vec_zz_pE proofs_mult;
		proofs_delta_mult.SetLength(m);
		proofs_mult.SetLength(m);
		open_mactag_h.SetLength(m);
		
		uint64_t* field_pos_value = new uint64_t[8];
		for(int i = 0; i < 8; i++){
			field_pos_value[i] = static_cast<uint64_t>(Fields[curindex]);
		}
		for(int i = 0; i < m; ++i){
			int pos = fieldindex[i];
			if(pos == curindex)
				continue;
			
			SwitchMod(pos);
			vec_zz_p sign_bit, temp_value;
			vec_zz_pE temp_mactag;
			zz_pE  *mactag_sign_bit;
			sign_bit.SetLength(length);
			temp_value.SetLength(length);
			temp_mactag.SetLength(length);

			// compute the sign bit over q_i
			// first of all, compute temp_value = open_c - r_airth
			for(int j = 0; j < length; ++j){
				temp_mactag[j] = -tuples[idx_mod].mactag_r_arith[pos][j];
				if(open_c[j]){
					temp_value[j] = 1 - tuples[idx_mod].r_arith[pos][j];
					// mactag remains the same, but the mackey should be changed
				}
				else{
					temp_value[j] = -tuples[idx_mod].r_arith[pos][j];
				}
			}

			
			// secondly, compute sign_bit = temp_value * s
			multiply_vec(pos, temp_value, tuples[idx_mod].s[pos], sign_bit, length);
			provemsg_Auth(pos, sign_bit, proofs_delta_mult[i], mactag_sign_bit, length);
			zz_pE * mactag_tempvalue_ptr = &temp_mactag[0];
			zz_pE * mactag_s_ptr = &tuples[idx_mod].mactag_s[pos][0];
			
			proofs_mult[i] = provemsg_mult_unmasked(pos, temp_value, mactag_tempvalue_ptr, tuples[idx_mod].s[pos], mactag_s_ptr, mactag_sign_bit, length);
			// merge the multiplication proofs
			add(pi.proofs_mult_A0[pos], pi.proofs_mult_A0[pos], proofs_mult[i][0]);
			add(pi.proofs_mult_A1[pos], pi.proofs_mult_A1[pos], proofs_mult[i][1]);

			

			// compute h
			// firstly, compute scaled_sign = sign_bit * Fields[curindex]
			vec_zz_p scaled_sign;
			vec_zz_pE mactag_scaled_sign;
			scaled_sign.SetLength(length);
			mactag_scaled_sign.SetLength(length);

			for(int j = 0; j < length; ++j){
				mul(scaled_sign[j], sign_bit[j], Fields[curindex]);
				mul(mactag_scaled_sign[j], mactag_sign_bit[j], Fields[curindex]);
			}

			// secondly, compute scaled_sign = scaled_sign + value_mask_x
			for(int j = 0; j < length; ++j){
				add(scaled_sign[j], scaled_sign[j], value_mask_x[j]);
				// mactag remains the same, but mackey should be changed
			}

			// finally, compute h = mask_x[i] - scaled_sign
			vec_zz_p h;
			h.SetLength(length);
			open_mactag_h[i].SetLength(length);

			for(int j = 0; j < length; ++j){
				sub(h[j], mask_x[i][j], scaled_sign[j]);
				sub(open_mactag_h[i][j], mactag_mask_x[i][j], mactag_scaled_sign[j]);
			}
		}

		consumed_point_mod_prove++;
		mod_time_prover += time_from(start);
	}

	void verifymsg_EQT_MOD(int * fieldindex, int m, int posindex, vector<zz_pE*>& mackey_x, int length, unsigned char * prg_seed, int length_seed, auxproofs_mod& aux_mod, vproofs& vpi){
		auto start = clock_start();
		int idx_mod = consumed_point_mod_verify;
		assert(idx_mod < times_mod);
		assert(length == N);
		consumed_point_mod_verify++;
		int curindex = fieldindex[posindex];

		auto& proofs_delta_mult = aux_mod.proofs_delta_mult;
		auto& proofs_delta_andgates = aux_mod.proofs_delta_andgates;
		auto& open_mask_x_pos = aux_mod.open_mask_x_pos;
		auto& open_c = aux_mod.open_c;
		auto& open_mactag_x_pos = aux_mod.open_mactag_mask_x_pos;
		auto& open_mactag_c = aux_mod.open_mactag_c;
		auto& open_mactag_h = aux_mod.open_mactag_h;
		
		auto& vproofs_andgates = vpi.vproofs_andgates;
		
		SetSeed(prg_seed, length_seed);
		PRG prg;
		prg.reseed(&zero_block); // just for time estimation

		// compute the mackeys of mask_x_i = t_i + x_i for each i < m
		vec_zz_pE mackey_mask_x[m];
		for(int i = 0; i < m; ++i){
			int pos = fieldindex[i];
			SwitchMod(pos);
			mackey_mask_x[i].SetLength(length);

			for(int j = 0; j < length; ++j){
				add(mackey_mask_x[i][j], mackey_x[i][j], tuples[idx_mod].mackey_t[pos][j]);
			}
		}

		// get the two's complement of -mask_x[posindex]
		SwitchMod(curindex);

		vector<vector<bool>> bits_mask_x;
		int num_bits = Fields_bitcount[curindex] + 1;
		vector<long> value_mask_x;
		zz_pE temp_pe;
		for(int j = 0; j < length; ++j){
			value_mask_x.push_back(open_mask_x_pos[j].LoopHole());

			mul(temp_pe, open_mask_x_pos[j], Delta[curindex]);
			sub(temp_pe, mackey_mask_x[posindex][j], temp_pe);
			// if(open_mactag_x_pos[j] != temp_pe){
			// 	cout << "VOLE checks for open_mask_x fail!\n";
			// 	return;
			// }
			
			bits_mask_x.push_back(getTwoComplement(-value_mask_x[j], num_bits));
		}

		
		for(int j = 0; j < length; ++j){
			
			// run an adder circuit to emulate comparison 
			block mackey_out;
			verifymsg_AdderCirc(num_bits, prg, tuples[idx_mod].mackey_bits_t_pos[j], bits_mask_x[j], mackey_out, proofs_delta_andgates[j],vproofs_andgates);


			// flip the sign bit, and the mackey should be changed
			mackey_out = mackey_out ^ Delta_binary;


			// compute open_c = out XOR r
			block open_mackey_c = mackey_out ^ tuples[idx_mod].mackey_r_bool[j];
			if(open_c[j]){
				open_mackey_c = open_mackey_c ^ Delta_binary;
				if(!cmpBlock(&open_mackey_c, &open_mactag_c[j], 1)){
					cout << "VOLE checks for open_c fail!\n";
					return;
				}
			}

		}

		vec_zz_pE proofs_mult;
		proofs_mult.SetLength(m);
		for(int i = 0; i < m; ++i){
			int pos = fieldindex[i];
			if(pos == curindex)
				continue;
			
			SwitchMod(pos);
			vec_zz_pE temp_mackey;
			zz_pE  *mackey_sign_bit;
			temp_mackey.SetLength(length);

			// compute the sign bit over q_i
			// first of all, compute temp_value = open_c - r_airth
			for(int j = 0; j < length; ++j){
				temp_mackey[j] = -tuples[idx_mod].mackey_r_arith[pos][j];
				if(open_c[j]){
					add(temp_mackey[j], temp_mackey[j], Delta[pos]);
				}
			}

			// secondly, compute sign_bit = temp_value * s
			verifymsg_Auth(pos, proofs_delta_mult[i], mackey_sign_bit, length);
			zz_pE * mackey_tempvalue_ptr = &temp_mackey[0];
			zz_pE * mackey_s_ptr = &tuples[idx_mod].mackey_s[pos][0];
			proofs_mult[i] = verifymsg_mult_unmasked(pos, mackey_tempvalue_ptr, mackey_s_ptr, mackey_sign_bit, length);
			// merge the multiplication proofs
			add(vpi.vproofs_mult_B[pos], vpi.vproofs_mult_B[pos], proofs_mult[i]);
			

			// compute h
			// firstly, compute scaled_sign = sign_bit * Fields[curindex]
			vec_zz_pE mackey_scaled_sign;
			mackey_scaled_sign.SetLength(length);
			for(int j = 0; j < length; ++j){
				mul(mackey_scaled_sign[j], mackey_sign_bit[j], Fields[curindex]);
			}

			// secondly, compute scaled_sign = scaled_sign + value_mask_x
			for(int j = 0; j < length; ++j){
				mul(temp_pe, value_mask_x[j], Delta[pos]);
				add(mackey_scaled_sign[j], mackey_scaled_sign[j], temp_pe);
			}

			// finally, compute h = mask_x[i] - scaled_sign
			zz_pE mackey_h;
			for(int j = 0; j < length; ++j){
				sub(mackey_h, mackey_mask_x[i][j], mackey_scaled_sign[j]);

				if(mackey_h != open_mactag_h[i][j]){
					cout << "VOLE checks for h fail!\n"; 
					return;
				}
			}
		}
		mod_time_verifier += time_from(start);
	}

	// return a vector (0, chi, chi^2, chi^3, ..., chi^{length-1})
	vec_zz_p PowerChi(int pos, zz_p chi, int length){
		SwitchMod(pos);

		vec_zz_p vec_chi;
		vec_chi.SetLength(length);
		for(int i = 0; i < length; ++i){
			if (i == 0)
				continue;
			else if(i == 1)
				vec_chi[i] = chi;
			else{
				mul(vec_chi[i], vec_chi[i-1], chi);
			}
		}

		return vec_chi;
	}

	// given chi, return the Lagrangian coefficients
	vec_zz_p getLagCoe(int pos, zz_p chi){
		SwitchMod(pos);

		// compute the L_all = (chi - NTTpoints[pos][0])*...*(chi - NTTpoints[pos][N-1])
		zz_p L_all, temp;
		for(int i = 0; i < N; ++i){
			if(i == 0)
				sub(L_all, chi, NTTpoints[pos][0]);
			else{
				sub(temp, chi, NTTpoints[pos][i]);
				mul(L_all, L_all, temp);
			}
		}

		vec_zz_p LagCoe;
		LagCoe.SetLength(N);
		for(int i = 0; i < N; ++i){
			sub(temp, chi, NTTpoints[pos][i]);
			mul(temp, temp, PreLagCoe[pos][i]);
			div(LagCoe[i], L_all, temp);
		}

		return LagCoe;
	}

	// given pos, MAC tags of [x] (coefficient form) and [y] (NTT form), the prover computes the MAC tags of 0; notice that, to achieve negligible soundness error, we need to repeat it for several times
	// NOTE: the length of mactag_x/mactag_y should be N!
	vec_zz_pE provemsg_EQTNTT(int pos, zz_pE* mactag_x, zz_pE* mactag_y, const vec_vec_zz_p& power_chi, const vec_vec_zz_p& LagCoe){
		//auto t_s = chrono::high_resolution_clock::now();
		assert(nttflag);
		num_ntt++;
		
		SwitchMod(pos);

		int num_rep = ntt_num_rep[pos];
		
		vec_zz_pE mactag_z;
		mactag_z.SetLength(num_rep);
		zz_pE mactag_u, mactag_v, temp;


		for(int i = 0; i < num_rep; ++i)
		{
			
			for(int j = 0; j < N; ++j)
			{
				// compute the mactag_u by \sum_j mactag_x[j] * chi^{j-1}
				if(j == 0)
				{
					mactag_u = mactag_x[j];
				}
				else
				{
					mul(temp, power_chi[i][j], mactag_x[j]);
					add(mactag_u, mactag_u, temp);
				}
						
			}

			// compute the mactag_v by \sum_j mactag_y[j] * LagCoe[i][j];
			// NOTE: use bit_reverse_table to find the correct index
			for(int j = 0; j < N; ++j){
				int ntt_index = bit_reverse_table[j];
				mul(temp, mactag_y[ntt_index], LagCoe[i][j]);
				if(j == 0)
					mactag_v = temp;
				else
					add(mactag_v, mactag_v, temp);
			}
			sub(mactag_z[i], mactag_u, mactag_v);
		}

		return mactag_z;
	}


	// given pos, MAC keys of [x] (coefficient form) and [y] (NTT form), the verifier computes the MAC keys of 0; notice that, to achieve negligible soundness error, we need to repeat it for several times
	// NOTE: the length of mactag_x/mactag_y should be N!
	vec_zz_pE verifymsg_EQTNTT(int pos, zz_pE* mackey_x, zz_pE* mackey_y, const vec_vec_zz_p& power_chi, const vec_vec_zz_p& LagCoe){
		SwitchMod(pos);

		assert(nttflag);

		int num_rep = ntt_num_rep[pos];
		
		vec_zz_pE mackey_z;
		mackey_z.SetLength(num_rep);
		zz_pE mackey_u, mackey_v, temp;

		for(int i = 0; i < num_rep; ++i){

			for(int j = 0; j < N; ++j){
				// compute the mackey_u by \sum_j mackey_x[j] * chi^{j-1}
				if(j == 0){
					mackey_u = mackey_x[j];
				}
				else{
					mul(temp, power_chi[i][j], mackey_x[j]);
					add(mackey_u, mackey_u, temp);

				}
			}	

			// compute the mackey_v by \sum_j mackey_y[j] * LagCoe[i][j]
			// NOTE: use bit_reverse_table to find the correct index
			for(int j = 0; j < N; ++j){
				int ntt_index = bit_reverse_table[j];
				mul(temp, mackey_y[ntt_index], LagCoe[i][j]);
				if(j == 0)
					mackey_v = temp;
				else
					add(mackey_v, mackey_v, temp);
			}

			

			sub(mackey_z[i], mackey_u, mackey_v);
		}

		return mackey_z;
	}
	

	/***************************************************************

          				Advanced Units of VOLE-ZK

	****************************************************************/
	// given two ciphertexts (x0, x1), (y0, y1) over Field[1],...,Field[m] if IfScaling = false; or Field[0], ..., Field[m-1] if IfScaling = true
	// compute d0 = x0*y0, d2 = x1*y1, d10 = x0*y1, d11 = x1*y0, d1 = d10+d11
	// compute the multiplication proofs for above 
	void provemsg_ciphertext_mult(int m, vec_vec_zz_p& x0_ptr, vec_vec_zz_p& x1_ptr, vec_vec_zz_p& y0_ptr, vec_vec_zz_p& y1_ptr, vector<zz_pE*>& mactag_x0_ptr, vector<zz_pE*>& mactag_x1_ptr, 
									vector<zz_pE*>& mactag_y0_ptr, vector<zz_pE*>& mactag_y1_ptr, unsigned char* prgseed, int length_seed, auxproofs_mult& aux_mult, proofs& proof,
									vec_vec_zz_p& d0, vec_vec_zz_p& d1, vec_vec_zz_p& d2, vector<zz_pE*>& mactag_d0_ptr, vector<zz_pE*>& mactag_d1_ptr, vector<zz_pE*>& mactag_d2_ptr){
		// compute the results
		vec_vec_zz_p d10, d11;
		d0.SetLength(m);
		d1.SetLength(m);
		d2.SetLength(m);
		d10.SetLength(m);
		d11.SetLength(m);
		for(int i = 0; i < m; ++i){
			int pos = i+1;
			SwitchMod(pos);
			multiply_vec(pos, x0_ptr[i], y0_ptr[i], d0[i], N);
			multiply_vec(pos, x0_ptr[i], y1_ptr[i], d10[i], N);
			multiply_vec(pos, x1_ptr[i], y0_ptr[i], d11[i], N);
			multiply_vec(pos, x1_ptr[i], y1_ptr[i], d2[i], N);
			add(d1[i], d10[i], d11[i]);
		}

		// prove the above results
		auto& proofs_delta_d0 = aux_mult.proofs_delta_d0;
		auto& proofs_delta_d10 = aux_mult.proofs_delta_d10;
		auto& proofs_delta_d11 = aux_mult.proofs_delta_d11;
		auto& proofs_delta_d2 = aux_mult.proofs_delta_d2;
		auto& proofs_mult_A0 = proof.proofs_mult_A0;
		auto& proofs_mult_A1 = proof.proofs_mult_A1;

		proofs_delta_d0.SetLength(m);
		proofs_delta_d10.SetLength(m);
		proofs_delta_d11.SetLength(m);
		proofs_delta_d2.SetLength(m);
		vec_vec_zz_pE proofs_mult_d0, proofs_mult_d10, proofs_mult_d11, proofs_mult_d2;
		proofs_mult_d0.SetLength(m);
		proofs_mult_d10.SetLength(m);
		proofs_mult_d11.SetLength(m);
		proofs_mult_d2.SetLength(m);
		mactag_d0_ptr.resize(m);
		mactag_d2_ptr.resize(m);
		mactag_d1_ptr.resize(m);
		SetSeed(prgseed, length_seed); // set the seed of PRG

		for(int i = 0; i < m; ++i){
			int pos = i+1;
			SwitchMod(pos);
			zz_pE  *tmp_d10, *tmp_d11;
			provemsg_Auth(pos, d0[i], proofs_delta_d0[i], mactag_d0_ptr[i], N);
			provemsg_Auth(pos, d10[i], proofs_delta_d10[i], tmp_d10, N);
			provemsg_Auth(pos, d11[i], proofs_delta_d11[i], tmp_d11, N);
			provemsg_Auth(pos, d2[i], proofs_delta_d2[i], mactag_d2_ptr[i], N);

			proofs_mult_d0[i] = provemsg_mult_unmasked(pos, x0_ptr[i], mactag_x0_ptr[i], y0_ptr[i], mactag_y0_ptr[i], mactag_d0_ptr[i], N);
			proofs_mult_d10[i] = provemsg_mult_unmasked(pos, x0_ptr[i], mactag_x0_ptr[i], y1_ptr[i], mactag_y1_ptr[i], tmp_d10, N);
			proofs_mult_d11[i] = provemsg_mult_unmasked(pos, x1_ptr[i], mactag_x1_ptr[i], y0_ptr[i], mactag_y0_ptr[i], tmp_d11, N);
			proofs_mult_d2[i] = provemsg_mult_unmasked(pos, x1_ptr[i], mactag_x1_ptr[i], y1_ptr[i], mactag_y1_ptr[i], mactag_d2_ptr[i], N);

			for(int j = 0; j < N; ++j){
				add(tmp_d10[j], tmp_d10[j], tmp_d11[j]);
			}
			mactag_d1_ptr[i]= tmp_d10;

			// merge the proofs
			add(proofs_mult_A0[pos], proofs_mult_A0[pos], proofs_mult_d0[i][0]);
			add(proofs_mult_A0[pos], proofs_mult_A0[pos], proofs_mult_d10[i][0]);
			add(proofs_mult_A0[pos], proofs_mult_A0[pos], proofs_mult_d11[i][0]);
			add(proofs_mult_A0[pos], proofs_mult_A0[pos], proofs_mult_d2[i][0]);

			add(proofs_mult_A1[pos], proofs_mult_A1[pos], proofs_mult_d0[i][1]);
			add(proofs_mult_A1[pos], proofs_mult_A1[pos], proofs_mult_d10[i][1]);
			add(proofs_mult_A1[pos], proofs_mult_A1[pos], proofs_mult_d11[i][1]);
			add(proofs_mult_A1[pos], proofs_mult_A1[pos], proofs_mult_d2[i][1]);
		}
	}

	// given mackeys of (x0, x1), (y0, y1) over Field[1],...,Field[m] if IfScaling = false; or Field[0], ..., Field[m-1] if IfScaling = true
	// given proofs_delta_d0, proofs_delta_d10, proofs_delta_d11, proofs_delta_d2
	// compute the verifier's messages for d0 = x0*y0, d2 = x1*y1, d10 = x0*y1, d11 = x1*y0, d1 = d10+d11
	void verifymsg_ciphertext_mult(int m, vector<zz_pE*>& mackey_x0_ptr, vector<zz_pE*>& mackey_x1_ptr, vector<zz_pE*>& mackey_y0_ptr, vector<zz_pE*>& mackey_y1_ptr, unsigned char* prgseed, int length_seed,
									const auxproofs_mult& aux_mult, vproofs& vproof, vector<zz_pE*>& mackey_d0_ptr, vector<zz_pE*>& mackey_d1_ptr, vector<zz_pE*>& mackey_d2_ptr){
		auto& proofs_delta_d0 = aux_mult.proofs_delta_d0;
		auto& proofs_delta_d10 = aux_mult.proofs_delta_d10;
		auto& proofs_delta_d11 = aux_mult.proofs_delta_d11;
		auto& proofs_delta_d2 = aux_mult.proofs_delta_d2;
		auto& vproofs_mult = vproof.vproofs_mult_B;

		mackey_d0_ptr.resize(m);
		mackey_d1_ptr.resize(m);
		mackey_d2_ptr.resize(m);
		zz_pE temp;
		SetSeed(prgseed, length_seed); // set the seed of PRG
		for(int i = 0; i < m; ++i){
			int pos = i+1;
			SwitchMod(pos);

			zz_pE *tmp_d10, *tmp_d11;
			verifymsg_Auth(pos, proofs_delta_d0[i], mackey_d0_ptr[i], N);
			verifymsg_Auth(pos, proofs_delta_d10[i], tmp_d10, N);
			verifymsg_Auth(pos, proofs_delta_d11[i], tmp_d11, N);
			verifymsg_Auth(pos, proofs_delta_d2[i], mackey_d2_ptr[i], N);

			temp = verifymsg_mult_unmasked(pos, mackey_x0_ptr[i], mackey_y0_ptr[i], mackey_d0_ptr[i], N);
			add(vproofs_mult[pos], vproofs_mult[pos], temp);

			temp = verifymsg_mult_unmasked(pos, mackey_x0_ptr[i], mackey_y1_ptr[i], tmp_d10, N);
			add(vproofs_mult[pos], vproofs_mult[pos], temp);

			temp = verifymsg_mult_unmasked(pos, mackey_x1_ptr[i], mackey_y0_ptr[i], tmp_d11, N);
			add(vproofs_mult[pos], vproofs_mult[pos], temp);

			temp = verifymsg_mult_unmasked(pos, mackey_x1_ptr[i], mackey_y1_ptr[i], mackey_d2_ptr[i], N);
			add(vproofs_mult[pos], vproofs_mult[pos], temp);

			for(int j = 0; j < N; ++j){
				add(tmp_d10[j], tmp_d10[j], tmp_d11[j]);
			}
			mackey_d1_ptr[i] = tmp_d10;
		}
	}

	// the following is the fixed version of provemsg_ciphertext_modswitch
	// given a vector {i_0, ..., i_{m-1}} of length m, a ciphertext (c0, c1) over Field[i_0] x ... x Field[i_{m-1}]
	// get rid of Field[i_{m-1}], i.e., output a new ciphertext (z0,z1) over Field[i_0] x ... x Field[i_{m-2}]
	void provemsg_ciphertext_modswitch(int * field, int m, const vec_vec_zz_p& c0, const vec_vec_zz_p& c1, vector<zz_pE*>& mactag_c0, vector<zz_pE*>& mactag_c1,  const SEALContext& context, const EncryptionParameters& parms,  
										unsigned char* prgseed, int length_seed, auxproofs_ms& aux_ms, vector<auxproofs_mod>& aux_mod, proofs& proof,
										vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1){
		
		auto& proofs_delta_last0_coe = aux_ms.proofs_delta_last0_coe; 
		auto& proofs_delta_last1_coe = aux_ms.proofs_delta_last1_coe; 
		auto& proofs_delta_u0 = aux_ms.proofs_delta_u0; 
		auto& proofs_delta_u1 = aux_ms.proofs_delta_u1; 
		auto& proofs_delta_u0_ntt = aux_ms.proofs_delta_u0_ntt; 
		auto& proofs_delta_u1_ntt = aux_ms.proofs_delta_u1_ntt;

		auto& proofs_NTT = proof.proofs_NTT; 
		auto& proofs_MOD_value = proof.proofs_MOD_value; 
		auto& proofs_MOD_mactag = proof.proofs_MOD_mactag;
		num_ms++;
		
		// compute the results
		auto& context_data = * context.get_context_data(parms.parms_id());
		// step1: last0_coe = INTT(last0), last1_coe = INTT(last1), where last0, last1 are the last rows of c0,c1
		int fieldindex_to_remove = field[m-1];
		SwitchMod(fieldindex_to_remove);
		uint64_t* temp0_for_ntt = new uint64_t[N];
		uint64_t* temp1_for_ntt = new uint64_t[N];
		for(int i = 0; i < N; ++i){
			conv(temp0_for_ntt[i], c0[m-1][i]); 
			conv(temp1_for_ntt[i], c1[m-1][i]); 
		}
		int fieldindex_original = (fieldindex_to_remove == 0) ? NumFields-1 : fieldindex_to_remove-1;
		auto& ntt_tables = context_data.small_ntt_tables()[fieldindex_original];
		auto temp0_iter = seal::util::iter(temp0_for_ntt);
		auto temp1_iter = seal::util::iter(temp1_for_ntt);
		seal::util::inverse_ntt_negacyclic_harvey(temp0_iter, ntt_tables);
		seal::util::inverse_ntt_negacyclic_harvey(temp1_iter, ntt_tables);
		vec_zz_p last0_coe, last1_coe;
		last0_coe.SetLength(N);
		last1_coe.SetLength(N);
		for(int i = 0; i < N; ++i){
			conv(last0_coe[i], temp0_for_ntt[i]);
			conv(last1_coe[i], temp1_for_ntt[i]);
		}

		// prove step1
		zz_pE* mactag_last0_coe, *mactag_last1_coe;
		provemsg_Auth(fieldindex_to_remove, last0_coe, proofs_delta_last0_coe, mactag_last0_coe, N);
		provemsg_Auth(fieldindex_to_remove, last1_coe, proofs_delta_last1_coe, mactag_last1_coe, N);

		vec_zz_pE proofs_last0_coe, proofs_last1_coe;
		nttvalue_gen(prgseed, length_seed);
		proofs_last0_coe = provemsg_EQTNTT(fieldindex_to_remove, mactag_last0_coe, mactag_c0[m-1], chi_vec[fieldindex_to_remove], LagCoe_vec[fieldindex_to_remove]);
		proofs_last1_coe = provemsg_EQTNTT(fieldindex_to_remove, mactag_last1_coe, mactag_c1[m-1], chi_vec[fieldindex_to_remove], LagCoe_vec[fieldindex_to_remove]);
		proofs_NTT[fieldindex_to_remove].append(proofs_last0_coe);
		proofs_NTT[fieldindex_to_remove].append(proofs_last1_coe);

		// step2: add (Fields[i_{m-1}]-1)/2 to last0_coe, last1_coe
		long half = Fields[fieldindex_to_remove] >> 1;
		for(int i = 0; i < N; ++i){
			add(last0_coe[i], last0_coe[i], half);
			add(last1_coe[i], last1_coe[i], half);
		}
		// mactag_last0_coe, mactag_last1_coe remains unchanged
		
		// step3a: u0[j] = last0_coe mod Field[i_j], u1[j] = last1_coe mod Field[i_j]
		vec_vec_zz_p u0, u1;
		u0.SetLength(m);
		u1.SetLength(m);
		long value0_to_mod[N], value1_to_mod[N];
		SwitchMod(fieldindex_to_remove);
		for(int i = 0; i < N; ++i){
			value0_to_mod[i] = last0_coe[i].LoopHole();
			value1_to_mod[i] = last1_coe[i].LoopHole();
		}
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);
			
			u0[i].SetLength(N);
			u1[i].SetLength(N);
			for(int j = 0; j < N; ++j){
				conv(u0[i][j], value0_to_mod[j]);
				conv(u1[i][j], value1_to_mod[j]);
			}
		}
		SwitchMod(fieldindex_to_remove);
		u0[m-1] = last0_coe;
		u1[m-1] = last1_coe;
		
		// prove step3
		vector<zz_pE*> mactag_u0, mactag_u1; 
		proofs_delta_u0.SetLength(m-1);
		proofs_delta_u1.SetLength(m-1);
		mactag_u0.resize(m);
		mactag_u1.resize(m);
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);

			provemsg_Auth(fieldindex, u0[i], proofs_delta_u0[i], mactag_u0[i], N);
			provemsg_Auth(fieldindex, u1[i], proofs_delta_u1[i], mactag_u1[i], N);
		}
		SwitchMod(fieldindex_to_remove);
		mactag_u0[m-1] = mactag_last0_coe;
		mactag_u1[m-1] = mactag_last1_coe;
		provemsg_EQT_MOD(field, m, m-1, u0, mactag_u0, N, prgseed, length_seed, aux_mod[consumed_point_mod_prove], proof);
		provemsg_EQT_MOD(field, m, m-1, u1, mactag_u1, N, prgseed, length_seed, aux_mod[consumed_point_mod_prove], proof);
		
		// step3b: u0 = u0 - half, u1 = u1 - half
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);
			
			for(int j = 0; j < N; ++j){
				sub(u0[i][j], u0[i][j], half);
				sub(u1[i][j], u1[i][j], half);
			}
		}
		// mactag_u0, mactag_u1 remain unchanged


		// step4: z0 = NTT(u0), z1 = NTT(u1)
		z0.SetLength(m-1);
		z1.SetLength(m-1);
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);

			for(int j = 0; j < N; ++j){
				conv(temp0_for_ntt[j], u0[i][j]);
				conv(temp1_for_ntt[j], u1[i][j]);
			}

			temp0_iter = seal::util::iter(temp0_for_ntt);
			temp1_iter = seal::util::iter(temp1_for_ntt);
			fieldindex_original = (fieldindex == 0) ? NumFields-1 : fieldindex-1;
			auto& ntt_tables2 = context_data.small_ntt_tables()[fieldindex_original];
			seal::util::ntt_negacyclic_harvey(temp0_iter, ntt_tables2);
			seal::util::ntt_negacyclic_harvey(temp1_iter, ntt_tables2);

			z0[i].SetLength(N);
			z1[i].SetLength(N);
			for(int j = 0; j < N; ++j){
				conv(z0[i][j], temp0_for_ntt[j]);
				conv(z1[i][j], temp1_for_ntt[j]);
			}
		}
		// prove step4
		proofs_delta_u0_ntt.SetLength(m-1);
		proofs_delta_u1_ntt.SetLength(m-1);
		vec_vec_zz_pE proofs_u0_ntt, proofs_u1_ntt;
		mactag_z0.resize(m-1);
		mactag_z1.resize(m-1);
		proofs_u0_ntt.SetLength(m-1);
		proofs_u1_ntt.SetLength(m-1);
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);
			provemsg_Auth(fieldindex, z0[i], proofs_delta_u0_ntt[i], mactag_z0[i], N);
			provemsg_Auth(fieldindex, z1[i], proofs_delta_u1_ntt[i], mactag_z1[i], N);

			proofs_u0_ntt[i] = provemsg_EQTNTT(fieldindex, mactag_u0[i], mactag_z0[i], chi_vec[fieldindex], LagCoe_vec[fieldindex]);
			proofs_u1_ntt[i] = provemsg_EQTNTT(fieldindex, mactag_u1[i], mactag_z1[i], chi_vec[fieldindex], LagCoe_vec[fieldindex]);

			proofs_NTT[fieldindex].append(proofs_u0_ntt[i]);
			proofs_NTT[fieldindex].append(proofs_u1_ntt[i]);
		}

		// step5: z0 = (c0 - z0) * (Field[i_{m-1}]^-1), z1 = (c1 - z1) * (Field[i_{m-1}]^-1)
		z0.SetLength(m-1);
		z1.SetLength(m-1);
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);

			z0[i].SetLength(N);
			z1[i].SetLength(N);
			for(int j = 0; j < N; ++j){
				sub(z0[i][j], c0[i][j], z0[i][j]);
				sub(z1[i][j], c1[i][j], z1[i][j]);
			}

			if(inverse_field[fieldindex_to_remove][fieldindex] == 0){
				cout << "Invalid RNS bases!";
			}
			else{
				mul(z0[i], z0[i], inverse_field[fieldindex_to_remove][fieldindex]);
				mul(z1[i], z1[i], inverse_field[fieldindex_to_remove][fieldindex]);
			}	
		}
		// update mactag_z0, mactag_z1
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);

			for(int j = 0; j < N; ++j){
				sub(mactag_z0[i][j], mactag_c0[i][j], mactag_z0[i][j]);
				sub(mactag_z1[i][j], mactag_c1[i][j], mactag_z1[i][j]);
			}

			if(inverse_field[fieldindex_to_remove][fieldindex] == 0){
				cout << "Invalid RNS bases!";
			}
			else{
				for(int j = 0; j < N; ++j){
					mul(mactag_z0[i][j], mactag_z0[i][j], inverse_field[fieldindex_to_remove][fieldindex]);
					mul(mactag_z1[i][j], mactag_z1[i][j], inverse_field[fieldindex_to_remove][fieldindex]);
				}
			}	
		}

		delete[] temp0_for_ntt;
		delete[] temp1_for_ntt;
	}

	// the following is the fixed version of verifymsg_ciphertext_modswitch
	void verifymsg_ciphertext_modswitch(int * field, int m, vector<zz_pE*>& mackey_c0, vector<zz_pE*>& mackey_c1,  const SEALContext& context, const EncryptionParameters& parms,  unsigned char* prgseed, int length_seed,
										const auxproofs_ms& aux_ms, vector<auxproofs_mod>& aux_mod, vproofs& vproof, vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1){
		
		auto& proofs_delta_last0_coe = aux_ms.proofs_delta_last0_coe; 
		auto& proofs_delta_last1_coe = aux_ms.proofs_delta_last1_coe; 
		auto& proofs_delta_u0 = aux_ms.proofs_delta_u0; 
		auto& proofs_delta_u1 = aux_ms.proofs_delta_u1; 
		auto& proofs_delta_u0_ntt = aux_ms.proofs_delta_u0_ntt; 
		auto& proofs_delta_u1_ntt = aux_ms.proofs_delta_u1_ntt;

		auto& vproofs_mult = vproof.vproofs_mult_B;
		auto& vproofs_NTT = vproof.vproofs_NTT; 
		auto& vproofs_MOD_mackey = vproof.vproofs_MOD_mackey;

		// verify step1: last0_coe = INTT(last0), last1_coe = INTT(last1), where last0, last1 are the last rows of c0,c1
		int fieldindex_to_remove = field[m-1];
		SwitchMod(fieldindex_to_remove);
		zz_pE* mackey_last0_coe, *mackey_last1_coe;
		verifymsg_Auth(fieldindex_to_remove, proofs_delta_last0_coe, mackey_last0_coe, N);
		verifymsg_Auth(fieldindex_to_remove, proofs_delta_last1_coe, mackey_last1_coe, N);

		vec_zz_pE vproofs_last0_coe, vproofs_last1_coe;
		nttvalue_gen(prgseed, length_seed);
		vproofs_last0_coe = verifymsg_EQTNTT(fieldindex_to_remove, mackey_last0_coe, mackey_c0[m-1], chi_vec[fieldindex_to_remove], LagCoe_vec[fieldindex_to_remove]);
		vproofs_last1_coe = verifymsg_EQTNTT(fieldindex_to_remove, mackey_last1_coe, mackey_c1[m-1], chi_vec[fieldindex_to_remove], LagCoe_vec[fieldindex_to_remove]);
		vproofs_NTT[fieldindex_to_remove].append(vproofs_last0_coe);
		vproofs_NTT[fieldindex_to_remove].append(vproofs_last1_coe);

		// update mackey_last0_coe, mackey_last1_coe
		long half = Fields[fieldindex_to_remove] >> 1;
		zz_pE temp;
		mul(temp, half, Delta[fieldindex_to_remove]);
		for(int i = 0; i < N; ++i){
			add(mackey_last0_coe[i], mackey_last0_coe[i], temp);
			add(mackey_last1_coe[i], mackey_last1_coe[i], temp);
		}

		// verify step3a: u0[j] = last0_coe mod Field[i_j], u1[j] = last1_coe mod Field[i_j]
		vector<zz_pE*> mackey_u0, mackey_u1; 
		mackey_u0.resize(m);
		mackey_u1.resize(m);
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);

			verifymsg_Auth(fieldindex, proofs_delta_u0[i], mackey_u0[i], N);
			verifymsg_Auth(fieldindex, proofs_delta_u1[i], mackey_u1[i], N);
		}
		SwitchMod(fieldindex_to_remove);
		mackey_u0[m-1] = mackey_last0_coe;
		mackey_u1[m-1] = mackey_last1_coe;
		verifymsg_EQT_MOD(field, m, m-1, mackey_u0, N, prgseed, length_seed, aux_mod[consumed_point_mod_verify], vproof);
		verifymsg_EQT_MOD(field, m, m-1, mackey_u1, N, prgseed, length_seed, aux_mod[consumed_point_mod_verify], vproof);

		// verify step3b: u0 = u0 - half, u1 = u1 - half
		// update mackey_u0, mackey_u1
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);
			
			mul(temp, half, Delta[fieldindex]);
			for(int j = 0; j < N; ++j){
				sub(mackey_u0[i][j], mackey_u0[i][j], temp);
				sub(mackey_u1[i][j], mackey_u1[i][j], temp);
			}
		}

		// verify step4: z0 = NTT(u0), z1 = NTT(u1)
		vec_vec_zz_pE vproofs_u0_ntt, vproofs_u1_ntt;
		mackey_z0.resize(m-1);
		mackey_z1.resize(m-1);
		vproofs_u0_ntt.SetLength(m-1);
		vproofs_u1_ntt.SetLength(m-1);
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);
			verifymsg_Auth(fieldindex, proofs_delta_u0_ntt[i], mackey_z0[i], N);
			verifymsg_Auth(fieldindex, proofs_delta_u1_ntt[i], mackey_z1[i], N);

			vproofs_u0_ntt[i] = verifymsg_EQTNTT(fieldindex, mackey_u0[i], mackey_z0[i], chi_vec[fieldindex], LagCoe_vec[fieldindex]);
			vproofs_u1_ntt[i] = verifymsg_EQTNTT(fieldindex, mackey_u1[i], mackey_z1[i], chi_vec[fieldindex], LagCoe_vec[fieldindex]);

			vproofs_NTT[fieldindex].append(vproofs_u0_ntt[i]);
			vproofs_NTT[fieldindex].append(vproofs_u1_ntt[i]);
		}

		// update mackey_z0, mackey_z1
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);

			for(int j = 0; j < N; ++j){
				sub(mackey_z0[i][j], mackey_c0[i][j], mackey_z0[i][j]);
				sub(mackey_z1[i][j], mackey_c1[i][j], mackey_z1[i][j]);
			}

			if(inverse_field[fieldindex_to_remove][fieldindex] == 0){
				cout << "Invalid RNS bases!";
			}
			else{
				for(int j = 0; j < N; ++j){
					mul(mackey_z0[i][j], mackey_z0[i][j], inverse_field[fieldindex_to_remove][fieldindex]);
					mul(mackey_z1[i][j], mackey_z1[i][j], inverse_field[fieldindex_to_remove][fieldindex]);
				}
			}	
		}
	}

	// the following is the fixed version of provemsg_ciphertext_modswitch
	void provemsg_BGV_modswitch(int * field, int m, const vec_vec_zz_p& c0, const vec_vec_zz_p& c1, vector<zz_pE*>& mactag_c0, vector<zz_pE*>& mactag_c1,  const SEALContext& context, const EncryptionParameters& parms,  
										unsigned char* prgseed, int length_seed, auxproofs_BGV_ms& aux_ms, vector<auxproofs_mod>& aux_mod, proofs& proof,
										vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1){
		assert(scheme_id == 1);
		auto& proofs_delta_last0_coe = aux_ms.proofs_delta_last0_coe; 
		auto& proofs_delta_last1_coe = aux_ms.proofs_delta_last1_coe; 
		auto& proofs_delta_neg_c0_last_mod_t = aux_ms.proofs_delta_neg_c0_last_mod_t; 
		auto& proofs_delta_neg_c1_last_mod_t = aux_ms.proofs_delta_neg_c1_last_mod_t;
		auto& proofs_delta_delta0_mod_qi  = aux_ms.proofs_delta_delta0_mod_qi;
		auto& proofs_delta_delta1_mod_qi  = aux_ms.proofs_delta_delta1_mod_qi;
		auto& proofs_delta_z0_ntt = aux_ms.proofs_delta_z0_ntt;
        auto& proofs_delta_z1_ntt = aux_ms.proofs_delta_z1_ntt;
		auto& proofs_delta_last0_coe_mod_qi = aux_ms.proofs_delta_last0_coe_mod_qi;
		auto& proofs_delta_last1_coe_mod_qi = aux_ms.proofs_delta_last1_coe_mod_qi;

		auto& proofs_NTT = proof.proofs_NTT; 

		num_ms++;
		
		// compute the results
		auto& context_data = * context.get_context_data(parms.parms_id());

		// step1: last0_coe = INTT(last0), last1_coe = INTT(last1), where last0, last1 are the last rows of c0,c1
		int fieldindex_to_remove = field[m-1];
		SwitchMod(fieldindex_to_remove);
		uint64_t* temp0_for_ntt = new uint64_t[N];
		uint64_t* temp1_for_ntt = new uint64_t[N];
		for(int i = 0; i < N; ++i){
			conv(temp0_for_ntt[i], c0[m-1][i]); 
			conv(temp1_for_ntt[i], c1[m-1][i]); 
		}
		int fieldindex_original = (fieldindex_to_remove == 0) ? NumFields-2 : fieldindex_to_remove-1; // NOTE: in BGV, the original index of scaling prime field is NumFields-2
		auto& ntt_tables = context_data.small_ntt_tables()[fieldindex_original];
		auto temp0_iter = seal::util::iter(temp0_for_ntt);
		auto temp1_iter = seal::util::iter(temp1_for_ntt);
		seal::util::inverse_ntt_negacyclic_harvey(temp0_iter, ntt_tables);
		seal::util::inverse_ntt_negacyclic_harvey(temp1_iter, ntt_tables);
		vec_zz_p last0_coe, last1_coe;
		last0_coe.SetLength(N);
		last1_coe.SetLength(N);
		for(int i = 0; i < N; ++i){
			conv(last0_coe[i], temp0_for_ntt[i]);
			conv(last1_coe[i], temp1_for_ntt[i]);
		}

		// prove step1
		zz_pE* mactag_last0_coe, *mactag_last1_coe;
		provemsg_Auth(fieldindex_to_remove, last0_coe, proofs_delta_last0_coe, mactag_last0_coe, N);
		provemsg_Auth(fieldindex_to_remove, last1_coe, proofs_delta_last1_coe, mactag_last1_coe, N);

		vec_zz_pE proofs_last0_coe, proofs_last1_coe;
		nttvalue_gen(prgseed, length_seed);
		proofs_last0_coe = provemsg_EQTNTT(fieldindex_to_remove, mactag_last0_coe, mactag_c0[m-1], chi_vec[fieldindex_to_remove], LagCoe_vec[fieldindex_to_remove]);
		proofs_last1_coe = provemsg_EQTNTT(fieldindex_to_remove, mactag_last1_coe, mactag_c1[m-1], chi_vec[fieldindex_to_remove], LagCoe_vec[fieldindex_to_remove]);
		proofs_NTT[fieldindex_to_remove].append(proofs_last0_coe);
		proofs_NTT[fieldindex_to_remove].append(proofs_last1_coe);


		// step2a: compute neg_c0_last_mod_t = last0_coe mod t, neg_c1_last_mod_t = last1_coe mod t
		vec_vec_zz_p neg_c0_last_mod_t, neg_c1_last_mod_t;
		neg_c0_last_mod_t.SetLength(2);
		neg_c1_last_mod_t.SetLength(2);
		neg_c0_last_mod_t[0].SetLength(N);
		neg_c1_last_mod_t[0].SetLength(N);
		neg_c0_last_mod_t[1].SetLength(N);
		neg_c1_last_mod_t[1].SetLength(N);
		long value0_to_mod[N], value1_to_mod[N];
		SwitchMod(fieldindex_to_remove);
		for(int i = 0; i < N; ++i){
			value0_to_mod[i] = last0_coe[i].LoopHole();
			value1_to_mod[i] = last1_coe[i].LoopHole();
			conv(neg_c0_last_mod_t[0][i], value0_to_mod[i]);
			conv(neg_c1_last_mod_t[0][i], value1_to_mod[i]);
		}
		SwitchMod(NumFields-1); // switch to Field[NumField-1], i.e., plain_modulus t
		for(int i = 0; i < N; ++i){
			conv(neg_c0_last_mod_t[1][i], value0_to_mod[i]);
			conv(neg_c1_last_mod_t[1][i], value1_to_mod[i]);
		}

		// prove step2a 
		vec_zz_p proofs_neg_c0_last_mod_t_value, proofs_neg_c1_last_mod_t_value;
		vec_zz_pE proofs_neg_c0_last_mod_t_mactag, proofs_neg_c1_last_mod_t_mactag;
		vector<zz_pE*> mactag_neg_c0_last_mod_t, mactag_neg_c1_last_mod_t;
		mactag_neg_c0_last_mod_t.resize(2);
		mactag_neg_c1_last_mod_t.resize(2);
		provemsg_Auth(NumFields-1, neg_c0_last_mod_t[1], proofs_delta_neg_c0_last_mod_t, mactag_neg_c0_last_mod_t[1], N);
		provemsg_Auth(NumFields-1, neg_c1_last_mod_t[1], proofs_delta_neg_c1_last_mod_t, mactag_neg_c1_last_mod_t[1], N);
		SwitchMod(fieldindex_to_remove);
		mactag_neg_c0_last_mod_t[0] = new zz_pE[N];
		mactag_neg_c1_last_mod_t[0] = new zz_pE[N];
		for(int i = 0; i < N; ++i){
			mactag_neg_c0_last_mod_t[0][i] = mactag_last0_coe[i];
			mactag_neg_c1_last_mod_t[0][i] = mactag_last1_coe[i];
		}
		int field_for_modt[2] = {fieldindex_to_remove, NumFields-1};
		provemsg_EQT_MOD(field_for_modt, 2, 0, neg_c0_last_mod_t, mactag_neg_c0_last_mod_t, N, prgseed, length_seed, aux_mod[consumed_point_mod_prove], proof);
		provemsg_EQT_MOD(field_for_modt, 2, 0, neg_c1_last_mod_t, mactag_neg_c1_last_mod_t, N, prgseed, length_seed, aux_mod[consumed_point_mod_prove], proof);

		// step2b: compute neg_c0_last_mod_t = -neg_c0_last_mod_t, neg_c1_last_mod_t = -neg_c1_last_mod_t
		SwitchMod(NumFields-1);
		for(int i = 0; i < N; ++i){
			neg_c0_last_mod_t[1][i] = -neg_c0_last_mod_t[1][i];
			neg_c1_last_mod_t[1][i] = -neg_c1_last_mod_t[1][i];
			mactag_neg_c0_last_mod_t[1][i] = -mactag_neg_c0_last_mod_t[1][i];
			mactag_neg_c1_last_mod_t[1][i] = -mactag_neg_c1_last_mod_t[1][i];
		}


		// step3: multiply  neg_c0_last_mod_t[1] and Field[fieldindex_to_remove]^{-1} mod t
		if(inverse_field[fieldindex_to_remove][NumFields-1] != 1){
			SwitchMod(NumFields-1);
			for(int i = 0; i < N; ++i){
				mul(neg_c0_last_mod_t[1][i], neg_c0_last_mod_t[1][i], inverse_field[fieldindex_to_remove][NumFields-1]);
				mul(neg_c1_last_mod_t[1][i], neg_c1_last_mod_t[1][i], inverse_field[fieldindex_to_remove][NumFields-1]);
				mul(mactag_neg_c0_last_mod_t[1][i], mactag_neg_c0_last_mod_t[1][i], inverse_field[fieldindex_to_remove][NumFields-1]);
				mul(mactag_neg_c1_last_mod_t[1][i], mactag_neg_c1_last_mod_t[1][i], inverse_field[fieldindex_to_remove][NumFields-1]);
			}
		}


		// step4: compute delta_mod_qi = neg_c0_last_mod_t[1] mod Field[field[i]]
		vec_vec_zz_p delta0_mod_qi, delta1_mod_qi;
		delta0_mod_qi.SetLength(m);
		delta1_mod_qi.SetLength(m);
		SwitchMod(NumFields-1);
		for(int i = 0; i < N; ++i){
			value0_to_mod[i] = neg_c0_last_mod_t[1][i].LoopHole();
			value1_to_mod[i] = neg_c1_last_mod_t[1][i].LoopHole();
		}
		delta0_mod_qi[m-1] = neg_c0_last_mod_t[1];
		delta1_mod_qi[m-1] = neg_c1_last_mod_t[1];
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);
			delta0_mod_qi[i].SetLength(N);
			delta1_mod_qi[i].SetLength(N);
			for(int j = 0; j < N; ++j){
				conv(delta0_mod_qi[i][j], value0_to_mod[j]);
				conv(delta1_mod_qi[i][j], value1_to_mod[j]);
			}
		}

		// prove step4
		vec_zz_p proofs_delta0_mod_qi_value, proofs_delta1_mod_qi_value;
		vec_zz_pE proofs_delta0_mod_qi_mactag, proofs_delta1_mod_qi_mactag;
		vector<zz_pE*> mactag_delta0_mod_qi, mactag_delta1_mod_qi;
		proofs_delta_delta0_mod_qi.SetLength(m-1);
		proofs_delta_delta1_mod_qi.SetLength(m-1);
		mactag_delta0_mod_qi.resize(m);
		mactag_delta1_mod_qi.resize(m);
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);

			provemsg_Auth(fieldindex, delta0_mod_qi[i], proofs_delta_delta0_mod_qi[i], mactag_delta0_mod_qi[i], N);
			provemsg_Auth(fieldindex, delta1_mod_qi[i], proofs_delta_delta1_mod_qi[i], mactag_delta1_mod_qi[i], N);
		}
		SwitchMod(NumFields-1);
		mactag_delta0_mod_qi[m-1] = mactag_neg_c0_last_mod_t[1];
		mactag_delta1_mod_qi[m-1] = mactag_neg_c1_last_mod_t[1];
		int fields_for_modqi[m];
		for(int i = 0; i < m-1; ++i){
			fields_for_modqi[i] = field[i];
		}
		fields_for_modqi[m-1] = NumFields-1;
		provemsg_EQT_MOD(fields_for_modqi, m, m-1, delta0_mod_qi, mactag_delta0_mod_qi, N, prgseed, length_seed, aux_mod[consumed_point_mod_prove], proof);
		provemsg_EQT_MOD(fields_for_modqi, m, m-1, delta1_mod_qi, mactag_delta1_mod_qi, N, prgseed, length_seed, aux_mod[consumed_point_mod_prove], proof);
		
		// step5: delta_mod_q_i *= Fields[fieldindex_to_remove] (mod Fields[field[i]])
		for(int i = 0; i < m-1; ++i){
			int pos = field[i];
			SwitchMod(pos);

			for(int j = 0; j < N; ++j){
				mul(delta0_mod_qi[i][j], delta0_mod_qi[i][j], Fields[fieldindex_to_remove]);
				mul(delta1_mod_qi[i][j], delta1_mod_qi[i][j], Fields[fieldindex_to_remove]);
				mul(mactag_delta0_mod_qi[i][j], mactag_delta0_mod_qi[i][j], Fields[fieldindex_to_remove]);
				mul(mactag_delta1_mod_qi[i][j], mactag_delta1_mod_qi[i][j], Fields[fieldindex_to_remove]);
			}
		}
	

		// step6a: compute last0_coe_mod_qi = last0_coe mod Field[field[i]], last1_coe_mod_qi = last1_coe mod Field[field[i]]
		vec_vec_zz_p last0_coe_mod_qi, last1_coe_mod_qi;
		last0_coe_mod_qi.SetLength(m);
		last1_coe_mod_qi.SetLength(m);
		for(int i = 0; i < m-1; ++i){
			int pos = field[i];
			SwitchMod(pos);

			last0_coe_mod_qi[i].SetLength(N);
			last1_coe_mod_qi[i].SetLength(N);
			for(int j = 0; j < N; ++j){
				conv(last0_coe_mod_qi[i][j], temp0_for_ntt[j]);// temp0_for_ntt stores the value of last_coe
				conv(last1_coe_mod_qi[i][j], temp1_for_ntt[j]);
			}
		}
		SwitchMod(fieldindex_to_remove);
		last0_coe_mod_qi[m-1] = last0_coe;
		last1_coe_mod_qi[m-1] = last1_coe;

		// prove step6a
		vec_zz_p proofs_last0_coe_mod_qi_value, proofs_last1_coe_mod_qi_value;
		vec_zz_pE proofs_last0_coe_mod_qi_mactag, proofs_last1_coe_mod_qi_mactag;
		vector<zz_pE*> mactag_last0_coe_mod_qi, mactag_last1_coe_mod_qi;
		proofs_delta_last0_coe_mod_qi.SetLength(m-1);
		proofs_delta_last1_coe_mod_qi.SetLength(m-1);
		mactag_last0_coe_mod_qi.resize(m);
		mactag_last1_coe_mod_qi.resize(m);
		for(int i = 0; i < m-1; ++i){
			int pos = field[i];
			SwitchMod(pos);

			provemsg_Auth(pos, last0_coe_mod_qi[i], proofs_delta_last0_coe_mod_qi[i], mactag_last0_coe_mod_qi[i], N);
			provemsg_Auth(pos, last1_coe_mod_qi[i], proofs_delta_last1_coe_mod_qi[i], mactag_last1_coe_mod_qi[i], N);
		}
		SwitchMod(fieldindex_to_remove);
		mactag_last0_coe_mod_qi[m-1] = mactag_last0_coe;
		mactag_last1_coe_mod_qi[m-1] = mactag_last1_coe;
		
		int field_for_mod_qi[m];
		for(int i = 0; i < m-1; ++i){
			field_for_mod_qi[i] = field[i];
		}
		field_for_mod_qi[m-1] = fieldindex_to_remove;
		provemsg_EQT_MOD(field_for_mod_qi, m, m-1, last0_coe_mod_qi, mactag_last0_coe_mod_qi, N, prgseed, length_seed, aux_mod[consumed_point_mod_prove], proof);
		provemsg_EQT_MOD(field_for_mod_qi, m, m-1, last1_coe_mod_qi, mactag_last1_coe_mod_qi, N, prgseed, length_seed, aux_mod[consumed_point_mod_prove], proof);

		// step6b: delta_mod_q_i+= last_coe
		for(int i = 0; i < m-1; ++i){
			int pos = field[i];
			SwitchMod(pos);

			for(int j = 0; j < N; ++j){
				add(delta0_mod_qi[i][j], delta0_mod_qi[i][j], last0_coe_mod_qi[i][j]); 
				add(delta1_mod_qi[i][j], delta1_mod_qi[i][j], last1_coe_mod_qi[i][j]);
				add(mactag_delta0_mod_qi[i][j], mactag_delta0_mod_qi[i][j], mactag_last0_coe_mod_qi[i][j]); 
				add(mactag_delta1_mod_qi[i][j], mactag_delta1_mod_qi[i][j], mactag_last1_coe_mod_qi[i][j]); 
			}
			
		}
		

		// step7: z0 = NTT(delta0_mod_q_i), z1 = NTT(delta1_mod_q_i)
		z0.SetLength(m-1);
		z1.SetLength(m-1);
		for(int i = 0; i < m-1; ++i){
			int pos = field[i];
			SwitchMod(pos);

			for(int j = 0; j < N; ++j){
				conv(temp0_for_ntt[j], delta0_mod_qi[i][j]);
				conv(temp1_for_ntt[j], delta1_mod_qi[i][j]);
			}
			auto temp_iter0 = seal::util::iter(temp0_for_ntt);
			auto temp_iter1 = seal::util::iter(temp1_for_ntt);
			
			fieldindex_original = (pos == 0) ? NumFields-2 : pos-1; // NOTE: in BGV, the original index of scaling prime field is NumFields-2
			auto& ntt_tables2 = context_data.small_ntt_tables()[fieldindex_original];
			seal::util::ntt_negacyclic_harvey(temp0_iter, ntt_tables2);
			seal::util::ntt_negacyclic_harvey(temp1_iter, ntt_tables2);

			z0[i].SetLength(N);
			z1[i].SetLength(N);
			for(int j = 0; j < N; ++j){
				conv(z0[i][j], temp0_for_ntt[j]);
				conv(z1[i][j], temp1_for_ntt[j]);
			}
		}

		// prove step7
		proofs_delta_z0_ntt.SetLength(m-1);
		proofs_delta_z1_ntt.SetLength(m-1);
		vec_vec_zz_pE proofs_z0_ntt, proofs_z1_ntt;
		mactag_z0.resize(m-1);
		mactag_z1.resize(m-1);
		proofs_z0_ntt.SetLength(m-1);
		proofs_z1_ntt.SetLength(m-1);
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);
			provemsg_Auth(fieldindex, z0[i], proofs_delta_z0_ntt[i], mactag_z0[i], N);
			provemsg_Auth(fieldindex, z1[i], proofs_delta_z1_ntt[i], mactag_z1[i], N);

			proofs_z0_ntt[i] = provemsg_EQTNTT(fieldindex, mactag_delta0_mod_qi[i], mactag_z0[i], chi_vec[fieldindex], LagCoe_vec[fieldindex]);
			proofs_z1_ntt[i] = provemsg_EQTNTT(fieldindex, mactag_delta1_mod_qi[i], mactag_z1[i], chi_vec[fieldindex], LagCoe_vec[fieldindex]);

			proofs_NTT[fieldindex].append(proofs_z0_ntt[i]);
			proofs_NTT[fieldindex].append(proofs_z1_ntt[i]);
		}
		

		// step8: z0 = c0 - z0; z1 = c1 - z1
		for(int i = 0; i < m-1; ++i){
			int pos = field[i];
			SwitchMod(pos);

			for(int j = 0; j < N; ++j){
				sub(z0[i][j], c0[i][j], z0[i][j]);
				sub(z1[i][j], c1[i][j], z1[i][j]);
				sub(mactag_z0[i][j], mactag_c0[i][j], mactag_z0[i][j]);
				sub(mactag_z1[i][j], mactag_c1[i][j], mactag_z1[i][j]);
			}
		}
		

		// step9: multiply  z0/z1 and Field[fieldindex_to_remove]^{-1} mod Fields[field[i]]
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);

			if(inverse_field[fieldindex_to_remove][fieldindex] == 0){
				cout << "Invalid RNS bases!";
			}
			else{
				for(int j = 0; j < N; ++j){
					mul(z0[i][j], z0[i][j], inverse_field[fieldindex_to_remove][fieldindex]);
					mul(z1[i][j], z1[i][j], inverse_field[fieldindex_to_remove][fieldindex]);
					mul(mactag_z0[i][j], mactag_z0[i][j], inverse_field[fieldindex_to_remove][fieldindex]);
					mul(mactag_z1[i][j], mactag_z1[i][j], inverse_field[fieldindex_to_remove][fieldindex]);
				}
			}	
		}
	}

	void verifymsg_BGV_modswitch(int * field, int m, vector<zz_pE*>& mackey_c0, vector<zz_pE*>& mackey_c1,  const SEALContext& context, const EncryptionParameters& parms,  
										unsigned char* prgseed, int length_seed, const auxproofs_BGV_ms& aux_ms, vector<auxproofs_mod>& aux_mod, vproofs& vproof,
										vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1){
		assert(scheme_id == 1);
		auto& proofs_delta_last0_coe = aux_ms.proofs_delta_last0_coe; 
		auto& proofs_delta_last1_coe = aux_ms.proofs_delta_last1_coe; 
		auto& proofs_delta_neg_c0_last_mod_t = aux_ms.proofs_delta_neg_c0_last_mod_t; 
		auto& proofs_delta_neg_c1_last_mod_t = aux_ms.proofs_delta_neg_c1_last_mod_t;
		auto& proofs_delta_delta0_mod_qi  = aux_ms.proofs_delta_delta0_mod_qi;
		auto& proofs_delta_delta1_mod_qi  = aux_ms.proofs_delta_delta1_mod_qi;
		auto& proofs_delta_z0_ntt = aux_ms.proofs_delta_z0_ntt;
        auto& proofs_delta_z1_ntt = aux_ms.proofs_delta_z1_ntt;
		auto& proofs_delta_last0_coe_mod_qi = aux_ms.proofs_delta_last0_coe_mod_qi;
		auto& proofs_delta_last1_coe_mod_qi = aux_ms.proofs_delta_last1_coe_mod_qi;

		auto& vproofs_NTT = vproof.vproofs_NTT; 
		auto& vproofs_MOD_mackey = vproof.vproofs_MOD_mackey;
		
		// compute the results
		auto& context_data = * context.get_context_data(parms.parms_id());

		// verify step1
		int fieldindex_to_remove = field[m-1];
		SwitchMod(fieldindex_to_remove);
		
		zz_pE* mackey_last0_coe, *mackey_last1_coe;
		verifymsg_Auth(fieldindex_to_remove, proofs_delta_last0_coe, mackey_last0_coe, N);
		verifymsg_Auth(fieldindex_to_remove, proofs_delta_last1_coe, mackey_last1_coe, N);

		vec_zz_pE vproofs_last0_coe, vproofs_last1_coe;
		nttvalue_gen(prgseed, length_seed);
		vproofs_last0_coe = verifymsg_EQTNTT(fieldindex_to_remove, mackey_last0_coe, mackey_c0[m-1], chi_vec[fieldindex_to_remove], LagCoe_vec[fieldindex_to_remove]);
		vproofs_last1_coe = verifymsg_EQTNTT(fieldindex_to_remove, mackey_last1_coe, mackey_c1[m-1], chi_vec[fieldindex_to_remove], LagCoe_vec[fieldindex_to_remove]);
		vproofs_NTT[fieldindex_to_remove].append(vproofs_last0_coe);
		vproofs_NTT[fieldindex_to_remove].append(vproofs_last1_coe);


		// verify step2a: compute neg_c0_last_mod_t = last0_coe mod t, neg_c1_last_mod_t = last1_coe mod t
		vec_zz_pE proofs_neg_c0_last_mod_t_mackey, proofs_neg_c1_last_mod_t_mackey;
		vector<zz_pE*> mackey_neg_c0_last_mod_t, mackey_neg_c1_last_mod_t;
		mackey_neg_c0_last_mod_t.resize(2);
		mackey_neg_c1_last_mod_t.resize(2);
		verifymsg_Auth(NumFields-1, proofs_delta_neg_c0_last_mod_t, mackey_neg_c0_last_mod_t[1], N);
		verifymsg_Auth(NumFields-1, proofs_delta_neg_c1_last_mod_t, mackey_neg_c1_last_mod_t[1], N);
		SwitchMod(fieldindex_to_remove);
		mackey_neg_c0_last_mod_t[0] = new zz_pE[N];
		mackey_neg_c1_last_mod_t[0] = new zz_pE[N];
		for(int i = 0; i < N; ++i){
			mackey_neg_c0_last_mod_t[0][i] = mackey_last0_coe[i];
			mackey_neg_c1_last_mod_t[0][i] = mackey_last1_coe[i];
		}
		int field_for_modt[2] = {fieldindex_to_remove, NumFields-1};
		verifymsg_EQT_MOD(field_for_modt, 2, 0, mackey_neg_c0_last_mod_t, N, prgseed, length_seed, aux_mod[consumed_point_mod_verify], vproof);
		verifymsg_EQT_MOD(field_for_modt, 2, 0, mackey_neg_c1_last_mod_t, N, prgseed, length_seed, aux_mod[consumed_point_mod_verify], vproof);
		

		// step2b: compute neg_c0_last_mod_t = -neg_c0_last_mod_t, neg_c1_last_mod_t = -neg_c1_last_mod_t
		SwitchMod(NumFields-1);
		for(int i = 0; i < N; ++i){
			mackey_neg_c0_last_mod_t[1][i] = -mackey_neg_c0_last_mod_t[1][i];
			mackey_neg_c1_last_mod_t[1][i] = -mackey_neg_c1_last_mod_t[1][i];
		}

		// step3: multiply  neg_c0_last_mod_t[1] and Field[fieldindex_to_remove]^{-1} mod t
		if(inverse_field[fieldindex_to_remove][NumFields-1] != 1){
			SwitchMod(NumFields-1);
			for(int i = 0; i < N; ++i){
				mul(mackey_neg_c0_last_mod_t[1][i], mackey_neg_c0_last_mod_t[1][i], inverse_field[fieldindex_to_remove][NumFields-1]);
				mul(mackey_neg_c1_last_mod_t[1][i], mackey_neg_c1_last_mod_t[1][i], inverse_field[fieldindex_to_remove][NumFields-1]);
			}
		}


		// verify step4: compute delta_mod_qi = neg_c0_last_mod_t[1] mod Field[field[i]]
		vec_zz_pE proofs_delta0_mod_qi_mackey, proofs_delta1_mod_qi_mackey;
		vector<zz_pE*> mackey_delta0_mod_qi, mackey_delta1_mod_qi;
		mackey_delta0_mod_qi.resize(m);
		mackey_delta1_mod_qi.resize(m);
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);

			verifymsg_Auth(fieldindex, proofs_delta_delta0_mod_qi[i], mackey_delta0_mod_qi[i], N);
			verifymsg_Auth(fieldindex, proofs_delta_delta1_mod_qi[i], mackey_delta1_mod_qi[i], N);
		}
		SwitchMod(NumFields-1);
		mackey_delta0_mod_qi[m-1] = mackey_neg_c0_last_mod_t[1];
		mackey_delta1_mod_qi[m-1] = mackey_neg_c1_last_mod_t[1];
		int fields_for_modqi[m];
		for(int i = 0; i < m-1; ++i){
			fields_for_modqi[i] = field[i];
		}
		fields_for_modqi[m-1] = NumFields-1;
		verifymsg_EQT_MOD(fields_for_modqi, m, m-1, mackey_delta0_mod_qi, N, prgseed, length_seed, aux_mod[consumed_point_mod_verify], vproof);
		verifymsg_EQT_MOD(fields_for_modqi, m, m-1, mackey_delta1_mod_qi, N, prgseed, length_seed, aux_mod[consumed_point_mod_verify], vproof);
		

		// step5: delta_mod_q_i *= Fields[fieldindex_to_remove] (mod Fields[field[i]])
		for(int i = 0; i < m-1; ++i){
			int pos = field[i];
			SwitchMod(pos);

			for(int j = 0; j < N; ++j){
				mul(mackey_delta0_mod_qi[i][j], mackey_delta0_mod_qi[i][j], Fields[fieldindex_to_remove]);
				mul(mackey_delta1_mod_qi[i][j], mackey_delta1_mod_qi[i][j], Fields[fieldindex_to_remove]);
			}
		}

		// verify step6a: compute last0_coe_mod_qi = last0_coe mod Field[field[i]], last1_coe_mod_qi = last1_coe mod Field[field[i]]
		vec_zz_pE proofs_last0_coe_mod_qi_mackey, proofs_last1_coe_mod_qi_mackey;
		vector<zz_pE*> mackey_last0_coe_mod_qi, mackey_last1_coe_mod_qi;
		mackey_last0_coe_mod_qi.resize(m);
		mackey_last1_coe_mod_qi.resize(m);
		for(int i = 0; i < m-1; ++i){
			int pos = field[i];
			SwitchMod(pos);

			verifymsg_Auth(pos, proofs_delta_last0_coe_mod_qi[i], mackey_last0_coe_mod_qi[i], N);
			verifymsg_Auth(pos, proofs_delta_last1_coe_mod_qi[i], mackey_last1_coe_mod_qi[i], N);
		}
		SwitchMod(fieldindex_to_remove);
		mackey_last0_coe_mod_qi[m-1] = mackey_last0_coe;
		mackey_last1_coe_mod_qi[m-1] = mackey_last1_coe;
		
		int field_for_mod_qi[m];
		for(int i = 0; i < m-1; ++i){
			field_for_mod_qi[i] = field[i];
		}
		field_for_mod_qi[m-1] = fieldindex_to_remove;
		verifymsg_EQT_MOD(field_for_mod_qi, m, m-1, mackey_last0_coe_mod_qi, N, prgseed, length_seed, aux_mod[consumed_point_mod_verify], vproof);
		verifymsg_EQT_MOD(field_for_mod_qi, m, m-1, mackey_last1_coe_mod_qi, N, prgseed, length_seed, aux_mod[consumed_point_mod_verify], vproof);

		// step6b: delta_mod_q_i+= last_coe
		for(int i = 0; i < m-1; ++i){
			int pos = field[i];
			SwitchMod(pos);

			for(int j = 0; j < N; ++j){
				add(mackey_delta0_mod_qi[i][j], mackey_delta0_mod_qi[i][j], mackey_last0_coe_mod_qi[i][j]); 
				add(mackey_delta1_mod_qi[i][j], mackey_delta1_mod_qi[i][j], mackey_last1_coe_mod_qi[i][j]); 
			}
			
		}

		// verify step7: z0 = NTT(delta0_mod_q_i), z1 = NTT(delta1_mod_q_i)
		vec_vec_zz_pE proofs_z0_ntt, proofs_z1_ntt;
		mackey_z0.resize(m-1);
		mackey_z1.resize(m-1);
		proofs_z0_ntt.SetLength(m-1);
		proofs_z1_ntt.SetLength(m-1);
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);
			verifymsg_Auth(fieldindex, proofs_delta_z0_ntt[i], mackey_z0[i], N);
			verifymsg_Auth(fieldindex, proofs_delta_z1_ntt[i], mackey_z1[i], N);

			proofs_z0_ntt[i] = verifymsg_EQTNTT(fieldindex, mackey_delta0_mod_qi[i], mackey_z0[i], chi_vec[fieldindex], LagCoe_vec[fieldindex]);
			proofs_z1_ntt[i] = verifymsg_EQTNTT(fieldindex, mackey_delta1_mod_qi[i], mackey_z1[i], chi_vec[fieldindex], LagCoe_vec[fieldindex]);

			vproofs_NTT[fieldindex].append(proofs_z0_ntt[i]);
			vproofs_NTT[fieldindex].append(proofs_z1_ntt[i]);
		}
		

		// step8: z0 = c0 - z0; z1 = c1 - z1
		for(int i = 0; i < m-1; ++i){
			int pos = field[i];
			SwitchMod(pos);

			for(int j = 0; j < N; ++j){
				sub(mackey_z0[i][j], mackey_c0[i][j], mackey_z0[i][j]);
				sub(mackey_z1[i][j], mackey_c1[i][j], mackey_z1[i][j]);
			}
		}
		

		// step9: multiply  z0/z1 and Field[fieldindex_to_remove]^{-1} mod Fields[field[i]]
		for(int i = 0; i < m-1; ++i){
			int fieldindex = field[i];
			SwitchMod(fieldindex);

			if(inverse_field[fieldindex_to_remove][fieldindex] == 0){
				cout << "Invalid RNS bases!";
			}
			else{
				for(int j = 0; j < N; ++j){
					mul(mackey_z0[i][j], mackey_z0[i][j], inverse_field[fieldindex_to_remove][fieldindex]);
					mul(mackey_z1[i][j], mackey_z1[i][j], inverse_field[fieldindex_to_remove][fieldindex]);
				}
			}	
		}
	}

	// the following is the fixed version of provemsg_ciphertext_keyswitch
	// given a ciphertext (c0, c1) over Field[1],...,Field[m], and switching key (swk_i)_{i in {1,2,...,m}} over Field[1],Field[2],...,Field[NumFields-1],Field[0]
	// apply "keyswitcing" operation on (c0,c1) and (swk_i), obtain (z0,z1)
	void provemsg_ciphertext_keyswitch(int m, const vec_vec_zz_p& c0, const vec_vec_zz_p& c1, vector<zz_pE*>& mactag_c0, vector<zz_pE*>& mactag_c1,  unsigned char* prgseed, int length_seed, 
									SEALContext& context, EncryptionParameters& parms, vector<PublicKey>& swk, auxproofs_ks& aux_ks, vector<auxproofs_mod>& aux_mod, proofs& proof, 
									vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1, bool IfFirstZero = true){
		auto& proofs_delta_c1_INTT = aux_ks.proofs_delta_c1_INTT;
		auto& proofs_delta_h_coe_mod = aux_ks.proofs_delta_h_coe_mod;
		auto& proofs_delta_h_ntt = aux_ks.proofs_delta_h_ntt;

		auto& proofs_NTT = proof.proofs_NTT; 
		auto& proofs_MOD_value = proof.proofs_MOD_value; 
		auto& proofs_MOD_mactag = proof.proofs_MOD_mactag;

		auto& context_data = * context.get_context_data(parms.parms_id());

		num_ks++;

		// step1: compute c1_coe = INTT(c1)
		
		uint64_t* c1_coe = new uint64_t[m*N]; 
		for(int i = 0; i < m; ++i){
			int pos = i+1;
			SwitchMod(pos);

			for(int j = 0; j < N; ++j){
				conv(c1_coe[i*N+j], c1[i][j]);
			}
			auto temp_iter = seal::util::iter(c1_coe + i*N);
			int pos_original = (pos == 0) ? NumFields-1 : pos-1;
			auto& ntt_tables = context_data.small_ntt_tables()[pos_original];
			seal::util::inverse_ntt_negacyclic_harvey(temp_iter, ntt_tables);
		}


		// prove step1
		vec_vec_zz_pE proofs_c1_INTT;
		vector<zz_pE*> mactag_c1_coe;
		proofs_delta_c1_INTT.SetLength(m);
		proofs_c1_INTT.SetLength(m);
		mactag_c1_coe.reserve(m);
		nttvalue_gen(prgseed, length_seed);
		
		
		for(int i = 0; i < m;++i){
			SwitchMod(i+1);
			provemsg_Auth(i+1, c1_coe+i*N, proofs_delta_c1_INTT[i], mactag_c1_coe[i], N);
			proofs_c1_INTT[i] =  provemsg_EQTNTT(i+1, mactag_c1_coe[i], mactag_c1[i], chi_vec[i+1], LagCoe_vec[i+1]);
			proofs_NTT[i+1].append(proofs_c1_INTT[i]);
		}

		// step2: compute h_coe[m], each h_coe[j] = c1_coe mod Field[i_j], and h_coe[j] is over Field[1],...,Field[m], Field[0]
		
		vec_vec_zz_p h_coe[m];
		for(int i = 0; i < m; ++i){
			h_coe[i].SetLength(m+1); // the last row of h_coe[i] is over Field[0]

			int pos = i+1;
			SwitchMod(pos);
			
			// construct h_coe[i]
			h_coe[i][i].SetLength(N);
			for(int k = 0; k < N; ++k){
				h_coe[i][i][k] = c1_coe[i*N+k]; // copy c1_coe[i*N+k] to be the i-th row of h_coe[i]
			}
			
			for(int j = 0; j < m; ++j){ // deal with Field[1], ... ,Field[m]
				if(j == i)
					continue;
				SwitchMod(j+1);
				h_coe[i][j].SetLength(N);
				
				if(Fields[pos] < Fields[j+1]){
					for(int k = 0; k < N; ++k){
						h_coe[i][j][k] = c1_coe[i*N+k]; // copy c1_coe[i*N+k] to be the j-th row of h_coe[i], if Fields[i+1] < Fields[j]
					}
				}
				else{
					for(int k = 0; k < N; ++k){
						conv(h_coe[i][j][k], c1_coe[i*N+k]); // set j-th row of h2_coe[i] to be value_to_mod mod Field[j]
					}
				}			
			}
			// deal with Field[0]
			SwitchMod(0);
			h_coe[i][m].SetLength(N);
			if(Fields[pos] < Fields[0]){
				for(int k = 0; k < N; ++k){
					h_coe[i][m][k] = c1_coe[i*N+k]; // copy c1_coe[i*N+k] to be the j-th row of h_coe[i], if Fields[i+1] < Fields[j]
				}
			}
			else{
				for(int k = 0; k < N; ++k){
					conv(h_coe[i][m][k], c1_coe[i*N+k]); // set j-th row of h2_coe[i] to be value_to_mod mod Field[0]
				}
			}
		}



		// prove step2
		
		vector<zz_pE*> mactag_h_coe[m];
		for(int i = 0; i < m; ++i){ // authenticate h_coe
			proofs_delta_h_coe_mod[i].SetLength(m+1);
			mactag_h_coe[i].reserve(m+1);
			for(int j = 0; j < m; ++j){
				provemsg_Auth(j+1, h_coe[i][j], proofs_delta_h_coe_mod[i][j], mactag_h_coe[i][j], N);
			}
			provemsg_Auth(0, h_coe[i][m], proofs_delta_h_coe_mod[i][m], mactag_h_coe[i][m], N);
		}

		
		int * fields_for_h_coe_mod = new int[m+1];
		for(int i = 0; i < m; ++i){
			fields_for_h_coe_mod[i] = i+1;
		}
		fields_for_h_coe_mod[m] = 0;
		for(int i = 0; i < m; ++i){
			provemsg_EQT_MOD(fields_for_h_coe_mod, m+1, i, h_coe[i], mactag_h_coe[i], N, prgseed, length_seed, aux_mod[consumed_point_mod_prove], proof);
		}
		delete[] c1_coe;



		// step3: compute h_ntt[i] = NTT(h_coe[i]), note that h_coe is over Field[1],...,Field[m], Field[0]
		
		vec_vec_zz_p h_ntt[m];
		uint64_t* temp_for_ntt = new uint64_t[N];
		for(int i = 0; i < m; ++i){
			h_ntt[i].SetLength(m+1); // the last row of h_ntt[i] is over Field[0]

			for(int j = 0; j < m; ++j){ // deal with Field[1], ... ,Field[m]
				SwitchMod(j+1);
				if(j == i){
					h_ntt[i][j] = c1[i]; // simply copy c1[i], so we can save NTT operations
					continue;
				}

				h_ntt[i][j].SetLength(N);
				for(int k = 0; k < N; ++k){
					conv(temp_for_ntt[k], h_coe[i][j][k]);
				}
				auto temp_iter = seal::util::iter(temp_for_ntt);
				int pos_original = j; // here j =  the originial index in seal = the updated index in vole-zk
				auto& ntt_tables = context_data.small_ntt_tables()[pos_original];
				seal::util::ntt_negacyclic_harvey_lazy(temp_iter, ntt_tables);

				for(int k = 0; k < N; ++k){
					conv(h_ntt[i][j][k], temp_for_ntt[k]);
				}
			}
			// deal with Field[0]
			SwitchMod(0);
			h_ntt[i][m].SetLength(N);
			for(int k = 0; k < N; ++k){
				conv(temp_for_ntt[k], h_coe[i][m][k]);
			}
			auto temp_iter = seal::util::iter(temp_for_ntt);
			int pos_original = NumFields-1;
			auto& ntt_tables = context_data.small_ntt_tables()[pos_original];
			seal::util::ntt_negacyclic_harvey_lazy(temp_iter, ntt_tables);
			for(int k = 0; k < N; ++k){
				conv(h_ntt[i][m][k], temp_for_ntt[k]);
			}
		} 
		
		// prove step3
		vector<zz_pE*> mactag_h_ntt[m];
		vec_vec_zz_pE proofs_h_ntt[m];
		for(int i = 0; i < m; ++i){ // authenticate h_ntt
			proofs_delta_h_ntt[i].SetLength(m+1);
			mactag_h_ntt[i].resize(m+1);
			proofs_h_ntt[i].SetLength(m+1);
			for(int j = 0; j < m; ++j){
				if( j == i ){
					mactag_h_ntt[i][j] = new zz_pE[N];	
					for(int k = 0; k < N; ++k){
						mactag_h_ntt[i][j][k] = mactag_c1[i][k];
					}
				}
				else{
					SwitchMod(j+1);
					provemsg_Auth(j+1, h_ntt[i][j], proofs_delta_h_ntt[i][j], mactag_h_ntt[i][j], N);
					proofs_h_ntt[i][j] = provemsg_EQTNTT(j+1, mactag_h_coe[i][j], mactag_h_ntt[i][j], chi_vec[j+1], LagCoe_vec[j+1]);
					proofs_NTT[j+1].append(proofs_h_ntt[i][j]);
				}
			}
			SwitchMod(0);
			provemsg_Auth(0, h_ntt[i][m], proofs_delta_h_ntt[i][m], mactag_h_ntt[i][m], N);
			proofs_h_ntt[i][m] = provemsg_EQTNTT(0, mactag_h_coe[i][m], mactag_h_ntt[i][m], chi_vec[0], LagCoe_vec[0]);
			proofs_NTT[0].append(proofs_h_ntt[i][m]);
		}

		
		// step4: extract swk0[i], swk1[i]
		
		vector<uint64_t*> swk0_data, swk1_data;
		swk0_data.reserve(m);
		swk1_data.reserve(m);
		for(int i = 0; i < m; ++i){
			swk0_data[i] = swk[i].data().data(0);
			swk1_data[i] = swk[i].data().data(1);
		}

		// step5: update (g0[i], g1[i]) = (h_ntt[i]*swk0[i], h_ntt[i]*swk1[i])
		
		
		vec_vec_zz_p g0[m]; // for efficiency consideration, we assign the value of g1[i] in h_ntt[i]
		for(int i = 0; i < m; ++i){
			g0[i].SetLength(m+1);
			for(int j = 0; j < m+1; ++j){
				SwitchMod(j);
				if(j == 0){
					multiply_vec(0, h_ntt[i][m], swk0_data[i]+(NumFields-1)*N, g0[i][m], N);
					multiply_vec(0, h_ntt[i][m], swk1_data[i]+(NumFields-1)*N, h_ntt[i][m], N);
				}
				else{
					multiply_vec(j, h_ntt[i][j-1], swk0_data[i]+(j-1)*N, g0[i][j-1], N);
					multiply_vec(j, h_ntt[i][j-1], swk1_data[i]+(j-1)*N, h_ntt[i][j-1], N);
				}
			}
		}

		for(int i = 0; i < m+1; ++i){
			SwitchMod(i);
			
			for(int j = 1; j < m; ++j){
				if(i == 0){
					add(g0[0][m], g0[0][m], g0[j][m]);
					add(h_ntt[0][m], h_ntt[0][m], h_ntt[j][m]);
				}
				else{
					add(g0[0][i-1], g0[0][i-1], g0[j][i-1]);
					add(h_ntt[0][i-1], h_ntt[0][i-1], h_ntt[j][i-1]);
				}
			}
		}


		vector<zz_pE *> mactag_g0;
		mactag_g0.reserve(m + 1);
		for(int i = 0; i < m + 1; ++i)
		{
			SwitchMod(i);
			// m may not equal to (NumFields -1)
			int i_index_1 = (i == 0) ? m : (i - 1);
			int i_index_2 = (i == 0) ? (NumFields - 1) : (i - 1);
			mactag_g0[i_index_1] = new zz_pE[N];
			zz_pE temp;
			for(int k = 0; k < m; ++k)
			{
				for(int j = 0; j < N; ++j)
				{
					mul(temp, mactag_h_ntt[k][i_index_1][j], swk0_data[k][i_index_2 * N + j]);
					add(mactag_g0[i_index_1][j], mactag_g0[i_index_1][j], temp);
				}
			}
		}


		// mactag_h_ntt only costs ~3 ms, leave them here.
		for(int i = 0; i < m; ++i){
			for(int j = 0; j < m+1; ++j){
				SwitchMod(j);
				if(j == 0){
					for(int k = 0; k < N; ++k){
						mul(mactag_h_ntt[i][m][k], mactag_h_ntt[i][m][k], swk1_data[i][(NumFields-1)*N+k]);
					}
				}
				else{
					for(int k = 0; k < N; ++k){
						mul(mactag_h_ntt[i][j-1][k], mactag_h_ntt[i][j-1][k], swk1_data[i][(j-1)*N+k]);
					}
				}
			}
		}

		for(int i = 0; i < m+1; ++i){
			SwitchMod(i);
			for(int j = 1; j < m; ++j){
				if(i == 0){
					for(int k = 0; k < N; ++k){
						add(mactag_h_ntt[0][m][k], mactag_h_ntt[0][m][k], mactag_h_ntt[j][m][k]);
					}
				}
				else{
					for(int k = 0; k < N; ++k){
						add(mactag_h_ntt[0][i-1][k], mactag_h_ntt[0][i-1][k], mactag_h_ntt[j][i-1][k]);
					}
				}
			}
		}

		// step7: perform modswitch on (g0[0], h_ntt[0])
		
		int* modswitchfield = new int[m+1];
		for(int i = 0; i < m; ++i){
			modswitchfield[i] = i+1;
		}
		modswitchfield[m] = 0;

		provemsg_ciphertext_modswitch(modswitchfield, m+1, g0[0], h_ntt[0], mactag_g0, mactag_h_ntt[0],  context, parms, prgseed, length_seed, aux_ks.proofs_ms, aux_mod, proof, z0, z1, mactag_z0, mactag_z1);
		// step8: (z0,z_1) = (c0, 0) + (c0_after, c1_after);
		
		if( IfFirstZero ){
			return;
		}
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			
			add(z0[i], c0[i], z0[i]);

			for(int j = 0; j < N; ++j){
				add(mactag_z0[i][j], mactag_c0[i][j], mactag_z0[i][j]);
			}
		}

		delete[] temp_for_ntt;

	}

	// the following is the fixed version of provemsg_ciphertext_keyswitch
	void verifymsg_ciphertext_keyswitch(int m, vector<zz_pE*>& mackey_c0, vector<zz_pE*>& mackey_c1,  unsigned char* prgseed, int length_seed, 
									SEALContext& context, EncryptionParameters& parms, vector<PublicKey>& swk, const auxproofs_ks& aux_ks, vector<auxproofs_mod>& aux_mod, vproofs& vproof, 
									vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1,  bool IfFirstZero = true){
		auto& proofs_delta_c1_INTT = aux_ks.proofs_delta_c1_INTT;
		auto& proofs_delta_h_coe_mod = aux_ks.proofs_delta_h_coe_mod;
		auto& proofs_delta_h_ntt = aux_ks.proofs_delta_h_ntt;

		auto& vproofs_NTT = vproof.vproofs_NTT; 
		auto& vproofs_MOD_mackey = vproof.vproofs_MOD_mackey;
		
		
		// verify step1: c1_coe = INTT(c1)
		vector<zz_pE*> mackey_c1_coe;
		vec_vec_zz_pE vproofs_c1_NTT;

		mackey_c1_coe.reserve(m);
		vproofs_c1_NTT.SetLength(m);
		nttvalue_gen(prgseed, length_seed);
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			verifymsg_Auth(i+1, proofs_delta_c1_INTT[i], mackey_c1_coe[i], N);
			vproofs_c1_NTT[i] = verifymsg_EQTNTT(i+1, mackey_c1_coe[i], mackey_c1[i], chi_vec[i+1], LagCoe_vec[i+1]);
			vproofs_NTT[i+1].append(vproofs_c1_NTT[i]);
		}

		// verify step2: h_coe = c1_coe mod Field[j], for j \in {1,2,3,...,m,0}
		vector<zz_pE*> mackey_h_coe[m];
		for(int i = 0; i < m; ++i){ // authenticate h_coe
			mackey_h_coe[i].reserve(m+1);
			for(int j = 0; j < m; ++j){
				verifymsg_Auth(j+1, proofs_delta_h_coe_mod[i][j], mackey_h_coe[i][j], N);
			}
			verifymsg_Auth(0, proofs_delta_h_coe_mod[i][m], mackey_h_coe[i][m], N);
		}
		
		
		int * fields_for_h_coe_mod = new int[m+1];
		for(int i = 0; i < m; ++i){
			fields_for_h_coe_mod[i] = i+1;
		}
		fields_for_h_coe_mod[m] = 0;
		for(int i = 0; i < m; ++i){
			verifymsg_EQT_MOD(fields_for_h_coe_mod, m+1, i, mackey_h_coe[i], N, prgseed, length_seed, aux_mod[consumed_point_mod_verify], vproof);
		}
		
		// verify step3: h_ntt = NTT(h_coe)
		vector<zz_pE*> mackey_h_ntt[m];
		vec_vec_zz_pE vproofs_h_ntt[m];
		for(int i = 0; i < m; ++i){ // authenticate h_ntt
			mackey_h_ntt[i].reserve(m+1);
			vproofs_h_ntt[i].SetLength(m+1);
			for(int j = 0; j < m; ++j){
				if( j == i ){
					mackey_h_ntt[i][j] = new zz_pE[N];
					for(int k = 0; k < N; ++k){
						mackey_h_ntt[i][j][k] = mackey_c1[i][k];
					}
				}
				else{
					SwitchMod(j+1);
					verifymsg_Auth(j+1, proofs_delta_h_ntt[i][j], mackey_h_ntt[i][j], N);
					vproofs_h_ntt[i][j] = verifymsg_EQTNTT(j+1, mackey_h_coe[i][j], mackey_h_ntt[i][j], chi_vec[j+1], LagCoe_vec[j+1]);
					vproofs_NTT[j+1].append(vproofs_h_ntt[i][j]);
				}
			}
			SwitchMod(0);
			verifymsg_Auth(0, proofs_delta_h_ntt[i][m], mackey_h_ntt[i][m], N);
			vproofs_h_ntt[i][m] = verifymsg_EQTNTT(0, mackey_h_coe[i][m], mackey_h_ntt[i][m], chi_vec[0], LagCoe_vec[0]);
			vproofs_NTT[0].append(vproofs_h_ntt[i][m]);
		}

		// step4: extract swk0[i], swk1[i]
		vector<uint64_t*> swk0_data, swk1_data;
		swk0_data.reserve(m);
		swk1_data.reserve(m);
		for(int i = 0; i < m; ++i){
			swk0_data[i] = swk[i].data().data(0);
			swk1_data[i] = swk[i].data().data(1);
		}


		vector<zz_pE *> mackey_g0;
		mackey_g0.reserve(m + 1);
		for(int i = 0; i < m + 1; ++i)
		{
			SwitchMod(i);
			// m may not equal to (NumFields -1)
			int i_index_1 = (i == 0) ? m : (i - 1);
			int i_index_2 = (i == 0) ? (NumFields - 1) : (i - 1);
			mackey_g0[i_index_1] = new zz_pE[N];
			zz_pE temp;
			for(int k = 0; k < m; ++k)
			{
				for(int j = 0; j < N; ++j)
				{
					mul(temp, mackey_h_ntt[k][i_index_1][j], swk0_data[k][i_index_2 * N + j]);
					add(mackey_g0[i_index_1][j], mackey_g0[i_index_1][j], temp);
				}
			}
		}


		for(int i = 0; i < m; ++i){
			for(int j = 0; j < m+1; ++j){
				SwitchMod(j);
				if(j == 0){
					for(int k = 0; k < N; ++k){
						mul(mackey_h_ntt[i][m][k], mackey_h_ntt[i][m][k], swk1_data[i][(NumFields-1)*N+k]);
					}
				}
				else{
					for(int k = 0; k < N; ++k){
						mul(mackey_h_ntt[i][j-1][k], mackey_h_ntt[i][j-1][k], swk1_data[i][(j-1)*N+k]);
					}
				}
			}
		}

		for(int i = 0; i < m+1; ++i){
			SwitchMod(i);
			for(int j = 1; j < m; ++j){
				if(i == 0){
					for(int k = 0; k < N; ++k){
						add(mackey_h_ntt[0][m][k], mackey_h_ntt[0][m][k], mackey_h_ntt[j][m][k]);
					}
				}
				else{
					for(int k = 0; k < N; ++k){
						add(mackey_h_ntt[0][i-1][k], mackey_h_ntt[0][i-1][k], mackey_h_ntt[j][i-1][k]);
					}
				}
			}
		}

		// verify modswitch on (g0[0], h_ntt[0])
		int* modswitchfield = new int[m+1];
		for(int i = 0; i < m; ++i){
			modswitchfield[i] = i+1;
		}
		modswitchfield[m] = 0;
		verifymsg_ciphertext_modswitch(modswitchfield, m+1, mackey_g0, mackey_h_ntt[0],  context, parms, prgseed, length_seed, aux_ks.proofs_ms, aux_mod, vproof, mackey_z0, mackey_z1);

		// verify step8: (z0,z_1) = (c0, 0) + (c0_after, c1_after);
		if(IfFirstZero){
			return;
		}
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);

			for(int j = 0; j < N; ++j){
				add(mackey_z0[i][j], mackey_c0[i][j], mackey_z0[i][j]);
			}
		}
	}

	// the following version is the fixed version of "provemsg_BGV_keyswitch"
	void provemsg_BGV_keyswitch(int m, const vec_vec_zz_p& c0, const vec_vec_zz_p& c1, vector<zz_pE*>& mactag_c0, vector<zz_pE*>& mactag_c1,  unsigned char* prgseed, int length_seed, 
									SEALContext& context, EncryptionParameters& parms, vector<PublicKey>& swk, auxproofs_BGV_ks& aux_ks, vector<auxproofs_mod>& aux_mod, proofs& proof, 
									vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1, bool IfFirstZero = true){
		auto& proofs_delta_c1_INTT = aux_ks.proofs_delta_c1_INTT;
		auto& proofs_delta_h_coe_mod = aux_ks.proofs_delta_h_coe_mod;
		auto& proofs_delta_h_ntt = aux_ks.proofs_delta_h_ntt;

		auto& proofs_NTT = proof.proofs_NTT; 
		auto& proofs_MOD_value = proof.proofs_MOD_value; 
		auto& proofs_MOD_mactag = proof.proofs_MOD_mactag;

		auto& context_data = * context.get_context_data(parms.parms_id());

		num_ks++;
		// step1: compute c1_coe = INTT(c1)
		uint64_t* c1_coe = new uint64_t[m*N]; 
		for(int i = 0; i < m; ++i){
			int pos = i+1;
			SwitchMod(pos);

			for(int j = 0; j < N; ++j){
				conv(c1_coe[i*N+j], c1[i][j]);
			}
			auto temp_iter = seal::util::iter(c1_coe + i*N);
			int pos_original = (pos == 0) ? NumFields-2 : pos-1;
			auto& ntt_tables = context_data.small_ntt_tables()[pos_original];
			seal::util::inverse_ntt_negacyclic_harvey(temp_iter, ntt_tables);
		}

		// prove step1
		vec_vec_zz_pE proofs_c1_INTT;
		vector<zz_pE*> mactag_c1_coe;
		proofs_delta_c1_INTT.SetLength(m);
		proofs_c1_INTT.SetLength(m);
		mactag_c1_coe.reserve(m);
		nttvalue_gen(prgseed, length_seed);
		for(int i = 0; i < m;++i){
			SwitchMod(i+1);
			
			provemsg_Auth(i+1, c1_coe+i*N, proofs_delta_c1_INTT[i], mactag_c1_coe[i], N);
			proofs_c1_INTT[i] =  provemsg_EQTNTT(i+1, mactag_c1_coe[i], mactag_c1[i], chi_vec[i+1], LagCoe_vec[i+1]);
			proofs_NTT[i+1].append(proofs_c1_INTT[i]);
		}

		// step2: compute h_coe[m], each h_coe[j] = c1_coe mod Field[i_j], and h_coe[j] is over Field[1],...,Field[m], Field[0]
		vec_vec_zz_p h_coe[m];
		for(int i = 0; i < m; ++i){
			h_coe[i].SetLength(m+1); // the last row of h_coe[i] is over Field[0]

			int pos = i+1;
			SwitchMod(pos);
			
			// construct h_coe[i]
			h_coe[i][i].SetLength(N);
			for(int k = 0; k < N; ++k){
				h_coe[i][i][k] = c1_coe[i*N+k]; // copy c1_coe[i*N+k] to be the i-th row of h_coe[i]
			}
			
			for(int j = 0; j < m; ++j){ // deal with Field[1], ... ,Field[m]
				if(j == i)
					continue;
				SwitchMod(j+1);
				h_coe[i][j].SetLength(N);
				
				if(Fields[pos] < Fields[j+1]){
					for(int k = 0; k < N; ++k){
						h_coe[i][j][k] = c1_coe[i*N+k]; // copy c1_coe[i*N+k] to be the j-th row of h_coe[i], if Fields[i+1] < Fields[j]
					}
				}
				else{
					for(int k = 0; k < N; ++k){
						conv(h_coe[i][j][k], c1_coe[i*N+k]); // set j-th row of h2_coe[i] to be value_to_mod mod Field[j]
					}
				}			
			}
			// deal with Field[0]
			SwitchMod(0);
			h_coe[i][m].SetLength(N);
			if(Fields[pos] < Fields[0]){
				for(int k = 0; k < N; ++k){
					h_coe[i][m][k] = c1_coe[i*N+k]; // copy c1_coe[i*N+k] to be the j-th row of h_coe[i], if Fields[i+1] < Fields[j]
				}
			}
			else{
				for(int k = 0; k < N; ++k){
					conv(h_coe[i][m][k], c1_coe[i*N+k]); // set j-th row of h2_coe[i] to be value_to_mod mod Field[0]
				}
			}
		}
		
		// prove step2
		vector<zz_pE*> mactag_h_coe[m];
		for(int i = 0; i < m; ++i){ // authenticate h_coe
			proofs_delta_h_coe_mod[i].SetLength(m+1);
			mactag_h_coe[i].reserve(m+1);
			for(int j = 0; j < m; ++j){
				provemsg_Auth(j+1, h_coe[i][j], proofs_delta_h_coe_mod[i][j], mactag_h_coe[i][j], N);
			}
			provemsg_Auth(0, h_coe[i][m], proofs_delta_h_coe_mod[i][m], mactag_h_coe[i][m], N);
		}

		vec_vec_zz_p proofs_mod_h_coe_value;
		vec_vec_zz_pE proofs_mod_h_coe_mactag;
		proofs_mod_h_coe_value.SetLength(m);
		proofs_mod_h_coe_mactag.SetLength(m);
		int * fields_for_h_coe_mod = new int[m+1];
		for(int i = 0; i < m; ++i){
			fields_for_h_coe_mod[i] = i+1;
		}
		fields_for_h_coe_mod[m] = 0;
		for(int i = 0; i < m; ++i){
			provemsg_EQT_MOD(fields_for_h_coe_mod, m+1, i, h_coe[i], mactag_h_coe[i], N, prgseed, length_seed, aux_mod[consumed_point_mod_prove], proof);
		}
		delete[] c1_coe;

		// step3: compute h_ntt[i] = NTT(h_coe[i]), note that h_coe is over Field[1],...,Field[m], Field[0]
		vec_vec_zz_p h_ntt[m];
		uint64_t* temp_for_ntt = new uint64_t[N];
		for(int i = 0; i < m; ++i){
			h_ntt[i].SetLength(m+1); // the last row of h_ntt[i] is over Field[0]

			for(int j = 0; j < m; ++j){ // deal with Field[1], ... ,Field[m]
				SwitchMod(j+1);
				if(j == i){
					h_ntt[i][j] = c1[i]; // simply copy c1[i], so we can save NTT operations
					continue;
				}

				h_ntt[i][j].SetLength(N);
				for(int k = 0; k < N; ++k){
					conv(temp_for_ntt[k], h_coe[i][j][k]);
				}
				auto temp_iter = seal::util::iter(temp_for_ntt);
				int pos_original = j; // here j =  the originial index in seal = the updated index in vole-zk
				auto& ntt_tables = context_data.small_ntt_tables()[pos_original];
				seal::util::ntt_negacyclic_harvey_lazy(temp_iter, ntt_tables);

				for(int k = 0; k < N; ++k){
					conv(h_ntt[i][j][k], temp_for_ntt[k]);
				}
			}
			// deal with Field[0]
			SwitchMod(0);
			h_ntt[i][m].SetLength(N);
			for(int k = 0; k < N; ++k){
				conv(temp_for_ntt[k], h_coe[i][m][k]);
			}
			auto temp_iter = seal::util::iter(temp_for_ntt);
			int pos_original = NumFields-2;
			auto& ntt_tables = context_data.small_ntt_tables()[pos_original];
			seal::util::ntt_negacyclic_harvey_lazy(temp_iter, ntt_tables);
			for(int k = 0; k < N; ++k){
				conv(h_ntt[i][m][k], temp_for_ntt[k]);
			}
		} 
		
		// prove step3
		vector<zz_pE*> mactag_h_ntt[m];
		vec_vec_zz_pE proofs_h_ntt[m];
		for(int i = 0; i < m; ++i){ // authenticate h_ntt
			
			proofs_delta_h_ntt[i].SetLength(m+1);
			mactag_h_ntt[i].reserve(m+1);
			proofs_h_ntt[i].SetLength(m+1);
			for(int j = 0; j < m; ++j){
				if( j == i ){
					mactag_h_ntt[i][j] = new zz_pE[N];	
					for(int k = 0; k < N; ++k){
						mactag_h_ntt[i][j][k] = mactag_c1[i][k];
					}
				}
				else{
					SwitchMod(j+1);
					provemsg_Auth(j+1, h_ntt[i][j], proofs_delta_h_ntt[i][j], mactag_h_ntt[i][j], N);
					proofs_h_ntt[i][j] = provemsg_EQTNTT(j+1, mactag_h_coe[i][j], mactag_h_ntt[i][j], chi_vec[j+1], LagCoe_vec[j+1]);
					proofs_NTT[j+1].append(proofs_h_ntt[i][j]);
				}
			}
			
			SwitchMod(0);
			provemsg_Auth(0, h_ntt[i][m], proofs_delta_h_ntt[i][m], mactag_h_ntt[i][m], N);
			proofs_h_ntt[i][m] = provemsg_EQTNTT(0, mactag_h_coe[i][m], mactag_h_ntt[i][m], chi_vec[0], LagCoe_vec[0]);
			proofs_NTT[0].append(proofs_h_ntt[i][m]);
		}
		
		// step4: extract swk0[i], swk1[i]
		vector<uint64_t*> swk0_data, swk1_data;
		swk0_data.reserve(m);
		swk1_data.reserve(m);
		for(int i = 0; i < m; ++i){
			swk0_data[i] = swk[i].data().data(0);
			swk1_data[i] = swk[i].data().data(1);
		}

		
		// step5: update (g0[i], g1[i]) = (h_ntt[i]*swk0[i], h_ntt[i]*swk1[i])
		vec_vec_zz_p g0[m]; // for efficiency consideration, we assign the value of g1[i] in h_ntt[i]
		for(int i = 0; i < m; ++i){
			g0[i].SetLength(m+1);
			for(int j = 0; j < m+1; ++j){
				SwitchMod(j);
				if(j == 0){
					multiply_vec(0, h_ntt[i][m], swk0_data[i]+(NumFields-2)*N, g0[i][m], N);
					multiply_vec(0, h_ntt[i][m], swk1_data[i]+(NumFields-2)*N, h_ntt[i][m], N);
				}
				else{
					multiply_vec(j, h_ntt[i][j-1], swk0_data[i]+(j-1)*N, g0[i][j-1], N);
					multiply_vec(j, h_ntt[i][j-1], swk1_data[i]+(j-1)*N, h_ntt[i][j-1], N);
				}
			}
		}

		// step6: compute (g0[0], h_ntt[0]) = \sum_i (g0[i], h_ntt[i])
		for(int i = 0; i < m+1; ++i){
			SwitchMod(i);
			
			for(int j = 1; j < m; ++j){
				if(i == 0){
					add(g0[0][m], g0[0][m], g0[j][m]);
					add(h_ntt[0][m], h_ntt[0][m], h_ntt[j][m]);
				}
				else{
					add(g0[0][i-1], g0[0][i-1], g0[j][i-1]);
					add(h_ntt[0][i-1], h_ntt[0][i-1], h_ntt[j][i-1]);
				}
			}
		}

		// compute the mactag of g0, g1
		/*
		vector<zz_pE*> mactag_g0[m];
		for(int i = 0; i < m; ++i){
			mactag_g0[i].reserve(m+1);
			for(int j = 0; j < m+1; ++j){
				SwitchMod(j);
				if(j == 0){
					mactag_g0[i][m] = new zz_pE[N];
					for(int k = 0; k < N; ++k){
						mul(mactag_g0[i][m][k], mactag_h_ntt[i][m][k], swk0_data[i][(NumFields-2)*N+k]);
						mul(mactag_h_ntt[i][m][k], mactag_h_ntt[i][m][k], swk1_data[i][(NumFields-2)*N+k]);
					}
				}
				else{
					mactag_g0[i][j-1] = new zz_pE[N];
					for(int k = 0; k < N; ++k){
						mul(mactag_g0[i][j-1][k], mactag_h_ntt[i][j-1][k], swk0_data[i][(j-1)*N+k]);
						mul(mactag_h_ntt[i][j-1][k], mactag_h_ntt[i][j-1][k], swk1_data[i][(j-1)*N+k]);
					}
				}
			}
		}
		// update the mactag of (g0[0], h_ntt[0])
		for(int i = 0; i < m+1; ++i){
			SwitchMod(i);
			for(int j = 1; j < m; ++j){
				if(i == 0){
					for(int k = 0; k < N; ++k){
						add(mactag_g0[0][m][k], mactag_g0[0][m][k], mactag_g0[j][m][k]);
						add(mactag_h_ntt[0][m][k], mactag_h_ntt[0][m][k], mactag_h_ntt[j][m][k]);
					}
				}
				else{
					for(int k = 0; k < N; ++k){
						add(mactag_g0[0][i-1][k], mactag_g0[0][i-1][k], mactag_g0[j][i-1][k]);
						add(mactag_h_ntt[0][i-1][k], mactag_h_ntt[0][i-1][k], mactag_h_ntt[j][i-1][k]);
					}
				}
			}
		}
		*/

		vector<zz_pE *> mactag_g0;
		mactag_g0.reserve(m + 1);
		for(int i = 0; i < m + 1; ++i)
		{
			SwitchMod(i);
			// m may not equal to (NumFields -1)
			int i_index_1 = (i == 0) ? m : (i - 1);
			int i_index_2 = (i == 0) ? (NumFields - 2) : (i - 1);
			mactag_g0[i_index_1] = new zz_pE[N];
			zz_pE temp;
			for(int k = 0; k < m; ++k)
			{
				for(int j = 0; j < N; ++j)
				{
					mul(temp, mactag_h_ntt[k][i_index_1][j], swk0_data[k][i_index_2 * N + j]);
					add(mactag_g0[i_index_1][j], mactag_g0[i_index_1][j], temp);
				}
			}
		}


		for(int i = 0; i < m; ++i){
			for(int j = 0; j < m+1; ++j){
				SwitchMod(j);
				if(j == 0){
					for(int k = 0; k < N; ++k){
						mul(mactag_h_ntt[i][m][k], mactag_h_ntt[i][m][k], swk1_data[i][(NumFields-2)*N+k]);
					}
				}
				else{
					for(int k = 0; k < N; ++k){
						mul(mactag_h_ntt[i][j-1][k], mactag_h_ntt[i][j-1][k], swk1_data[i][(j-1)*N+k]);
					}
				}
			}
		}

		for(int i = 0; i < m+1; ++i){
			SwitchMod(i);
			for(int j = 1; j < m; ++j){
				if(i == 0){
					for(int k = 0; k < N; ++k){
						add(mactag_h_ntt[0][m][k], mactag_h_ntt[0][m][k], mactag_h_ntt[j][m][k]);
					}
				}
				else{
					for(int k = 0; k < N; ++k){
						add(mactag_h_ntt[0][i-1][k], mactag_h_ntt[0][i-1][k], mactag_h_ntt[j][i-1][k]);
					}
				}
			}
		}

		
		// step7: perform modswitch on (g0[0], h_ntt[0])
		int* modswitchfield = new int[m+1];
		for(int i = 0; i < m; ++i){
			modswitchfield[i] = i+1;
		}
		modswitchfield[m] = 0;
		provemsg_BGV_modswitch(modswitchfield, m+1, g0[0], h_ntt[0], mactag_g0, mactag_h_ntt[0],  context, parms, prgseed, length_seed, aux_ks.proofs_ms, aux_mod, proof, z0, z1, mactag_z0, mactag_z1);

		// step8: (z0,z_1) = (c0, 0) + (c0_after, c1_after);
		if( IfFirstZero ){
			return;
		}
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			
			add(z0[i], c0[i], z0[i]);

			for(int j = 0; j < N; ++j){
				add(mactag_z0[i][j], mactag_c0[i][j], mactag_z0[i][j]);
			}
		}

		delete[] temp_for_ntt;
	}

	void verifymsg_BGV_keyswitch(int m, vector<zz_pE*>& mackey_c0, vector<zz_pE*>& mackey_c1,  unsigned char* prgseed, int length_seed, 
									SEALContext& context, EncryptionParameters& parms, vector<PublicKey>& swk, const auxproofs_BGV_ks& aux_ks, vector<auxproofs_mod>& aux_mod, vproofs& vproof, 
									vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1,  bool IfFirstZero = true){
		auto& proofs_delta_c1_INTT = aux_ks.proofs_delta_c1_INTT;
		auto& proofs_delta_h_coe_mod = aux_ks.proofs_delta_h_coe_mod;
		auto& proofs_delta_h_ntt = aux_ks.proofs_delta_h_ntt;

		auto& vproofs_NTT = vproof.vproofs_NTT; 
		auto& vproofs_MOD_mackey = vproof.vproofs_MOD_mackey;
		
		
		// verify step1: c1_coe = INTT(c1)
		vector<zz_pE*> mackey_c1_coe;
		vec_vec_zz_pE vproofs_c1_NTT;

		mackey_c1_coe.reserve(m);
		vproofs_c1_NTT.SetLength(m);
		nttvalue_gen(prgseed, length_seed);
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			verifymsg_Auth(i+1, proofs_delta_c1_INTT[i], mackey_c1_coe[i], N);
			vproofs_c1_NTT[i] = verifymsg_EQTNTT(i+1, mackey_c1_coe[i], mackey_c1[i], chi_vec[i+1], LagCoe_vec[i+1]);
			vproofs_NTT[i+1].append(vproofs_c1_NTT[i]);
		}

		// verify step2: h_coe = c1_coe mod Field[j], for j \in {1,2,3,...,m,0}
		vector<zz_pE*> mackey_h_coe[m];
		for(int i = 0; i < m; ++i){ // authenticate h_coe
			mackey_h_coe[i].reserve(m+1);
			for(int j = 0; j < m; ++j){
				verifymsg_Auth(j+1, proofs_delta_h_coe_mod[i][j], mackey_h_coe[i][j], N);
			}
			verifymsg_Auth(0, proofs_delta_h_coe_mod[i][m], mackey_h_coe[i][m], N);
		}
		vec_vec_zz_pE vproofs_mod_h_coe_mackey;
		vproofs_mod_h_coe_mackey.SetLength(m);
		int * fields_for_h_coe_mod = new int[m+1];
		for(int i = 0; i < m; ++i){
			fields_for_h_coe_mod[i] = i+1;
		}
		fields_for_h_coe_mod[m] = 0;
		for(int i = 0; i < m; ++i){
			verifymsg_EQT_MOD(fields_for_h_coe_mod, m+1, i, mackey_h_coe[i], N, prgseed, length_seed, aux_mod[consumed_point_mod_verify], vproof);
		}
		

		// verify step3: h_ntt = NTT(h_coe)
		vector<zz_pE*> mackey_h_ntt[m];
		vec_vec_zz_pE vproofs_h_ntt[m];
		for(int i = 0; i < m; ++i){ // authenticate h_ntt
			mackey_h_ntt[i].reserve(m+1);
			vproofs_h_ntt[i].SetLength(m+1);
			for(int j = 0; j < m; ++j){
				if( j == i ){
					mackey_h_ntt[i][j] = new zz_pE[N];
					for(int k = 0; k < N; ++k){
						mackey_h_ntt[i][j][k] = mackey_c1[i][k];
					}
				}
				else{
					SwitchMod(j+1);
					verifymsg_Auth(j+1, proofs_delta_h_ntt[i][j], mackey_h_ntt[i][j], N);
					vproofs_h_ntt[i][j] = verifymsg_EQTNTT(j+1, mackey_h_coe[i][j], mackey_h_ntt[i][j], chi_vec[j+1], LagCoe_vec[j+1]);
					vproofs_NTT[j+1].append(vproofs_h_ntt[i][j]);
				}
			}
			SwitchMod(0);
			verifymsg_Auth(0, proofs_delta_h_ntt[i][m], mackey_h_ntt[i][m], N);
			vproofs_h_ntt[i][m] = verifymsg_EQTNTT(0, mackey_h_coe[i][m], mackey_h_ntt[i][m], chi_vec[0], LagCoe_vec[0]);
			vproofs_NTT[0].append(vproofs_h_ntt[i][m]);
		}

		// step4: extract swk0[i], swk1[i]
		vector<uint64_t*> swk0_data, swk1_data;
		swk0_data.reserve(m);
		swk1_data.reserve(m);
		for(int i = 0; i < m; ++i){
			swk0_data[i] = swk[i].data().data(0);
			swk1_data[i] = swk[i].data().data(1);
		}

		// step5: (g0[i], h_ntt[i]) = (h_ntt[i]*swk0[i], h_ntt[i]*swk1[i])
		// update the mackey of g0, h_ntt
		//vector<zz_pE*> mackey_g0[m]; 
		//for(int i = 0; i < m; ++i){
		//	mackey_g0[i].reserve(m+1);
		//	for(int j = 0; j < m+1; ++j){
		//		SwitchMod(j);
		//		if(j == 0){
		//			mackey_g0[i][m] = new zz_pE[N];
		//			for(int k = 0; k < N; ++k){
		//				mul(mackey_g0[i][m][k], mackey_h_ntt[i][m][k], swk0_data[i][(NumFields-2)*N+k]);
		//				mul(mackey_h_ntt[i][m][k], mackey_h_ntt[i][m][k], swk1_data[i][(NumFields-2)*N+k]);
		//			}
		//		}
		//		else{
		//			mackey_g0[i][j-1] = new zz_pE[N];
		//			for(int k = 0; k < N; ++k){
		//				mul(mackey_g0[i][j-1][k], mackey_h_ntt[i][j-1][k], swk0_data[i][(j-1)*N+k]);
		//				mul(mackey_h_ntt[i][j-1][k], mackey_h_ntt[i][j-1][k], swk1_data[i][(j-1)*N+k]);
		//			}
		//		}
		//	}
		//}

		// update the mackey of (g0[0], h_ntt[0])

		//for(int i = 0; i < m+1; ++i){
		//	SwitchMod(i);
		//	for(int j = 1; j < m; ++j){
		//		if(i == 0){
		//			for(int k = 0; k < N; ++k){
		//				add(mackey_g0[0][m][k], mackey_g0[0][m][k], mackey_g0[j][m][k]);
		//				add(mackey_h_ntt[0][m][k], mackey_h_ntt[0][m][k], mackey_h_ntt[j][m][k]);
		//			}
		//		}
		//		else{
		//			for(int k = 0; k < N; ++k){
		//				add(mackey_g0[0][i-1][k], mackey_g0[0][i-1][k], mackey_g0[j][i-1][k]);
		//				add(mackey_h_ntt[0][i-1][k], mackey_h_ntt[0][i-1][k], mackey_h_ntt[j][i-1][k]);
		//			}
		//		}
		//	}
		//}

		vector<zz_pE *> mackey_g0;
		mackey_g0.reserve(m + 1);
		for(int i = 0; i < m + 1; ++i)
		{
			SwitchMod(i);
			// m may not equal to (NumFields -1)
			int i_index_1 = (i == 0) ? m : (i - 1);
			int i_index_2 = (i == 0) ? (NumFields - 2) : (i - 1);
			mackey_g0[i_index_1] = new zz_pE[N];
			zz_pE temp;
			for(int k = 0; k < m; ++k)
			{
				for(int j = 0; j < N; ++j)
				{
					mul(temp, mackey_h_ntt[k][i_index_1][j], swk0_data[k][i_index_2 * N + j]);
					add(mackey_g0[i_index_1][j], mackey_g0[i_index_1][j], temp);
				}
			}
		}


		for(int i = 0; i < m; ++i){
			for(int j = 0; j < m+1; ++j){
				SwitchMod(j);
				if(j == 0){
					for(int k = 0; k < N; ++k){
						mul(mackey_h_ntt[i][m][k], mackey_h_ntt[i][m][k], swk1_data[i][(NumFields-2)*N+k]);
					}
				}
				else{
					for(int k = 0; k < N; ++k){
						mul(mackey_h_ntt[i][j-1][k], mackey_h_ntt[i][j-1][k], swk1_data[i][(j-1)*N+k]);
					}
				}
			}
		}

		for(int i = 0; i < m+1; ++i){
			SwitchMod(i);
			for(int j = 1; j < m; ++j){
				if(i == 0){
					for(int k = 0; k < N; ++k){
						add(mackey_h_ntt[0][m][k], mackey_h_ntt[0][m][k], mackey_h_ntt[j][m][k]);
					}
				}
				else{
					for(int k = 0; k < N; ++k){
						add(mackey_h_ntt[0][i-1][k], mackey_h_ntt[0][i-1][k], mackey_h_ntt[j][i-1][k]);
					}
				}
			}
		}

		// verify modswitch on (g0[0], h_ntt[0])
		int* modswitchfield = new int[m+1];
		for(int i = 0; i < m; ++i){
			modswitchfield[i] = i+1;
		}
		modswitchfield[m] = 0;
		verifymsg_BGV_modswitch(modswitchfield, m+1, mackey_g0, mackey_h_ntt[0],  context, parms, prgseed, length_seed, aux_ks.proofs_ms, aux_mod, vproof, mackey_z0, mackey_z1);

		// verify step8: (z0,z_1) = (c0, 0) + (c0_after, c1_after);
		if(IfFirstZero){
			return;
		}
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);

			for(int j = 0; j < N; ++j){
				add(mackey_z0[i][j], mackey_c0[i][j], mackey_z0[i][j]);
			}
		}
	}

	// the following is the fixed version of provemsg_ciphertext_relin
	// given a ciphertext (d0,d1,d2) over Field[1],...,Field[m]
	// apply "relin" operation on (d0,d1,d2) and obtain (z0,z1)
	void provemsg_ciphertext_relin(int m, const vec_vec_zz_p& d0, const vec_vec_zz_p& d1, const vec_vec_zz_p& d2, vector<zz_pE*>& mactag_d0_ptr, vector<zz_pE*>& mactag_d1_ptr, vector<zz_pE*>& mactag_d2_ptr, 
									unsigned char* prgseed, int length_seed, SEALContext& context, EncryptionParameters& parms, vector<PublicKey>& relinkey, 
									auxproofs_ks& proofs_ks, vector<auxproofs_mod>& aux_mod, proofs& proof,
									vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1){
		
		// compute the results
		auto& context_data = * context.get_context_data(parms.parms_id());
		// step1: apply keyswitching on (0, d2) and relinkey, and obtain (c0, c1)
		vec_vec_zz_p zero_cipher;
		vector<zz_pE*> mactag_zero_cipher_ptr;
		provemsg_ciphertext_keyswitch(m, zero_cipher, d2, mactag_zero_cipher_ptr, mactag_d2_ptr, prgseed, length_seed, context, parms, relinkey, proofs_ks, aux_mod, proof,
										z0, z1, mactag_z0, mactag_z1);
		
		// step2: (z0, z1) = (d0, d1) + (z0, z1)
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			
			add(z0[i], d0[i], z0[i]);
			add(z1[i], d1[i], z1[i]);
			
			for(int j = 0; j < N; ++j){
				add(mactag_z0[i][j], mactag_d0_ptr[i][j], mactag_z0[i][j]);
				add(mactag_z1[i][j], mactag_d1_ptr[i][j], mactag_z1[i][j]);
			}
		}
		
	}

	// the following is the fixed version of provemsg_ciphertext_relin
	void verifymsg_ciphertext_relin(int m, vector<zz_pE*>& mackey_d0, vector<zz_pE*>& mackey_d1, vector<zz_pE*>& mackey_d2, unsigned char* prgseed, int length_seed, SEALContext& context, EncryptionParameters& parms, 
									vector<PublicKey>& relinkey, const auxproofs_ks& proofs_ks, vector<auxproofs_mod>& aux_mod,  vproofs& vproof, vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1){
		
		vector<zz_pE*> mackey_zero_cipher;
		verifymsg_ciphertext_keyswitch(m, mackey_zero_cipher, mackey_d2, prgseed, length_seed, context, parms, relinkey, proofs_ks, aux_mod, vproof, mackey_z0, mackey_z1);
		
		// step2: (z0, z1) = (d0, d1) + (c0, c1)
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);

			for(int j = 0; j < N; ++j){
				add(mackey_z0[i][j], mackey_d0[i][j], mackey_z0[i][j]);
				add(mackey_z1[i][j], mackey_d1[i][j], mackey_z1[i][j]);
			}
		}
	}

	// the following is the fixed version of "provemsg_BGV_relin"
	void provemsg_BGV_relin(int m, const vec_vec_zz_p& d0, const vec_vec_zz_p& d1, const vec_vec_zz_p& d2, vector<zz_pE*>& mactag_d0_ptr, vector<zz_pE*>& mactag_d1_ptr, vector<zz_pE*>& mactag_d2_ptr, 
									unsigned char* prgseed, int length_seed, SEALContext& context, EncryptionParameters& parms, vector<PublicKey>& relinkey, 
									auxproofs_BGV_ks& proofs_ks, vector<auxproofs_mod>& aux_mod, proofs& proof,
									vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1){
		
		// compute the results
		auto& context_data = * context.get_context_data(parms.parms_id());
		// step1: apply keyswitching on (0, d2) and relinkey, and obtain (c0, c1)
		vec_vec_zz_p zero_cipher;
		vector<zz_pE*> mactag_zero_cipher_ptr;

		
		provemsg_BGV_keyswitch(m, zero_cipher, d2, mactag_zero_cipher_ptr, mactag_d2_ptr, prgseed, length_seed, context, parms, relinkey, proofs_ks, aux_mod, proof,
										z0, z1, mactag_z0, mactag_z1);
		
		// step2: (z0, z1) = (d0, d1) + (z0, z1)
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			
			add(z0[i], d0[i], z0[i]);
			add(z1[i], d1[i], z1[i]);
			
			for(int j = 0; j < N; ++j){
				add(mactag_z0[i][j], mactag_d0_ptr[i][j], mactag_z0[i][j]);
				add(mactag_z1[i][j], mactag_d1_ptr[i][j], mactag_z1[i][j]);
			}
		}	
	}

	void verifymsg_BGV_relin(int m, vector<zz_pE*>& mackey_d0, vector<zz_pE*>& mackey_d1, vector<zz_pE*>& mackey_d2, unsigned char* prgseed, int length_seed, SEALContext& context, EncryptionParameters& parms, 
									vector<PublicKey>& relinkey, const auxproofs_BGV_ks& proofs_ks, vector<auxproofs_mod>& aux_mod, vproofs& vproof, vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1){
		
		vector<zz_pE*> mackey_zero_cipher;
		verifymsg_BGV_keyswitch(m, mackey_zero_cipher, mackey_d2, prgseed, length_seed, context, parms, relinkey, proofs_ks, aux_mod, vproof, mackey_z0, mackey_z1);
		
		// step2: (z0, z1) = (d0, d1) + (c0, c1)
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);

			for(int j = 0; j < N; ++j){
				add(mackey_z0[i][j], mackey_d0[i][j], mackey_z0[i][j]);
				add(mackey_z1[i][j], mackey_d1[i][j], mackey_z1[i][j]);
			}
		}
	}


	// the following is the fixed version of "provemsg_ciphertext_rotate"
	void provemsg_ciphertext_rotate(int m, const vec_vec_zz_p& c0, const vec_vec_zz_p& c1, vector<zz_pE*>& mactag_c0, vector<zz_pE*>& mactag_c1, int step,  unsigned char* prgseed, int length_seed, 
									SEALContext& context, EncryptionParameters& parms, GaloisKeys& totalgalkeys, auxproofs_ks& proofs_ks, vector<auxproofs_mod>& aux_mod, proofs& proof,
									vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1){
		auto& context_data = * context.get_context_data(parms.parms_id());
		// step1: generate the permutation table
		auto galois_tool = context_data.galois_tool();
		uint32_t galois_etl = galois_tool->get_elt_from_step(step);
		auto index = get_index_from_elt(galois_etl);
		vector<PublicKey> gal_key = totalgalkeys.key(galois_etl);
		
		generate_permutation_table(galois_etl, index);

		vec_vec_zz_p tmp0 , tmp1;
		vector<zz_pE*> mactag_tmp0, mactag_tmp1;
		tmp0.SetLength(m);
		tmp1.SetLength(m);
		mactag_tmp0.resize(m);
		mactag_tmp1.resize(m);
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			tmp0[i].SetLength(N);
			tmp1[i].SetLength(N);
			mactag_tmp0[i] = new zz_pE[N];
			mactag_tmp1[i] = new zz_pE[N];

			for(int j = 0; j < N; ++j){
				tmp0[i][j] = c0[i][permutation_table[index][j]];
				tmp1[i][j] = c1[i][permutation_table[index][j]];
				mactag_tmp0[i][j] = mactag_c0[i][permutation_table[index][j]];
				mactag_tmp1[i][j] = mactag_c1[i][permutation_table[index][j]];
			}
		}
		// step2: perform the key switching on (0, tmp1) and obtain (z0,z1)
		vec_vec_zz_p zero_cipher;
		vector<zz_pE*> mactag_zero_cipher_ptr;
		provemsg_ciphertext_keyswitch(m, zero_cipher, tmp1, mactag_zero_cipher_ptr, mactag_tmp1, prgseed, length_seed, context, parms, gal_key, proofs_ks, aux_mod, proof, z0, z1, mactag_z0, mactag_z1);

		// step3: compute (z0, z1):= (z0, z1) + (tmp0, 0)
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			
			for(int j = 0; j < N; ++j){
				add(z0[i][j], z0[i][j], tmp0[i][j]);
				add(mactag_z0[i][j], mactag_z0[i][j], mactag_tmp0[i][j]);
			}
		}

	}

	void verifymsg_ciphertext_rotate(int m, vector<zz_pE*>& mackey_c0, vector<zz_pE*>& mackey_c1, int step, unsigned char* prgseed, int length_seed, SEALContext& context, EncryptionParameters& parms, GaloisKeys& totalgalkeys, 
									auxproofs_ks& proofs_ks,vector<auxproofs_mod>& aux_mod, vproofs& vproof, vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1){
		auto& context_data = * context.get_context_data(parms.parms_id());
		// step1: generate the permutation table
		auto galois_tool = context_data.galois_tool();
		uint32_t galois_etl = galois_tool->get_elt_from_step(step);
		auto index = get_index_from_elt(galois_etl);
		vector<PublicKey> gal_key = totalgalkeys.key(galois_etl);
		
		generate_permutation_table(galois_etl, index);

		vector<zz_pE*> mackey_tmp0, mackey_tmp1;
		mackey_tmp0.resize(m);
		mackey_tmp1.resize(m);
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			mackey_tmp0[i] = new zz_pE[N];
			mackey_tmp1[i] = new zz_pE[N];

			for(int j = 0; j < N; ++j){
				mackey_tmp0[i][j] = mackey_c0[i][permutation_table[index][j]];
				mackey_tmp1[i][j] = mackey_c1[i][permutation_table[index][j]];
			}
		}
		// step2: perform the key switching 
		vector<zz_pE*> mackey_zero_cipher;
		verifymsg_ciphertext_keyswitch(m, mackey_zero_cipher, mackey_tmp1, prgseed, length_seed, context, parms, gal_key, proofs_ks, aux_mod, vproof, mackey_z0, mackey_z1);

		// step3: compute (z0, z1):= (z0, z1) + (tmp0, 0)
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			
			for(int j = 0; j < N; ++j){
				add(mackey_z0[i][j], mackey_z0[i][j], mackey_tmp0[i][j]);
			}
		}
	}

	// the following is the fixed version of "provemsg_BGV_rotate"
	void provemsg_BGV_rotate(int m, const vec_vec_zz_p& c0, const vec_vec_zz_p& c1, vector<zz_pE*>& mactag_c0, vector<zz_pE*>& mactag_c1, int step,  unsigned char* prgseed, int length_seed, 
									SEALContext& context, EncryptionParameters& parms, GaloisKeys& totalgalkeys, auxproofs_BGV_ks& proofs_ks, vector<auxproofs_mod>& aux_mod, proofs& proof,
									vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1){
		auto& context_data = * context.get_context_data(parms.parms_id());
		// step1: generate the permutation table
		auto galois_tool = context_data.galois_tool();
		uint32_t galois_etl = galois_tool->get_elt_from_step(step);
		auto index = get_index_from_elt(galois_etl);
		vector<PublicKey> gal_key = totalgalkeys.key(galois_etl);
		
		generate_permutation_table(galois_etl, index);

		vec_vec_zz_p tmp0 , tmp1;
		vector<zz_pE*> mactag_tmp0, mactag_tmp1;
		tmp0.SetLength(m);
		tmp1.SetLength(m);
		mactag_tmp0.resize(m);
		mactag_tmp1.resize(m);
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			tmp0[i].SetLength(N);
			tmp1[i].SetLength(N);
			mactag_tmp0[i] = new zz_pE[N];
			mactag_tmp1[i] = new zz_pE[N];

			for(int j = 0; j < N; ++j){
				tmp0[i][j] = c0[i][permutation_table[index][j]];
				tmp1[i][j] = c1[i][permutation_table[index][j]];
				mactag_tmp0[i][j] = mactag_c0[i][permutation_table[index][j]];
				mactag_tmp1[i][j] = mactag_c1[i][permutation_table[index][j]];
			}
		}
		// step2: perform the key switching on (0, tmp1) and obtain (z0,z1)
		vec_vec_zz_p zero_cipher;
		vector<zz_pE*> mactag_zero_cipher_ptr;
		provemsg_BGV_keyswitch(m, zero_cipher, tmp1, mactag_zero_cipher_ptr, mactag_tmp1, prgseed, length_seed, context, parms, gal_key, proofs_ks, aux_mod, proof, z0, z1, mactag_z0, mactag_z1);

		// step3: compute (z0, z1):= (z0, z1) + (tmp0, 0)
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			
			for(int j = 0; j < N; ++j){
				add(z0[i][j], z0[i][j], tmp0[i][j]);
				add(mactag_z0[i][j], mactag_z0[i][j], mactag_tmp0[i][j]);
			}
		}
	}

	void verifymsg_BGV_rotate(int m, vector<zz_pE*>& mackey_c0, vector<zz_pE*>& mackey_c1, int step, unsigned char* prgseed, int length_seed, SEALContext& context, EncryptionParameters& parms, GaloisKeys& totalgalkeys, 
									auxproofs_BGV_ks& proofs_ks, vector<auxproofs_mod>& aux_mod, vproofs& vproof, vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1){
		auto& context_data = * context.get_context_data(parms.parms_id());
		// step1: generate the permutation table
		auto galois_tool = context_data.galois_tool();
		uint32_t galois_etl = galois_tool->get_elt_from_step(step);
		auto index = get_index_from_elt(galois_etl);
		vector<PublicKey> gal_key = totalgalkeys.key(galois_etl);
		
		generate_permutation_table(galois_etl, index);

		vector<zz_pE*> mackey_tmp0, mackey_tmp1;
		mackey_tmp0.resize(m);
		mackey_tmp1.resize(m);
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			mackey_tmp0[i] = new zz_pE[N];
			mackey_tmp1[i] = new zz_pE[N];

			for(int j = 0; j < N; ++j){
				mackey_tmp0[i][j] = mackey_c0[i][permutation_table[index][j]];
				mackey_tmp1[i][j] = mackey_c1[i][permutation_table[index][j]];
			}
		}
		// step2: perform the key switching 
		vector<zz_pE*> mackey_zero_cipher;
		verifymsg_BGV_keyswitch(m, mackey_zero_cipher, mackey_tmp1, prgseed, length_seed, context, parms, gal_key, proofs_ks, aux_mod, vproof, mackey_z0, mackey_z1);

		// step3: compute (z0, z1):= (z0, z1) + (tmp0, 0)
		for(int i = 0; i < m; ++i){
			SwitchMod(i+1);
			
			for(int j = 0; j < N; ++j){
				add(mackey_z0[i][j], mackey_z0[i][j], mackey_tmp0[i][j]);
			}
		}
	}

	// given authenticated (c0, c1), simply drop the last drop_times components
	void provemsg_ciphertext_modswitch_drop(int numfields, int drop_times, vec_vec_zz_p& c0, vec_vec_zz_p& c1, vector<zz_pE*>& mactag_c0, vector<zz_pE*>& mactag_c1, vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1){
		int numfields_dest = numfields - drop_times;
		z0.SetLength(numfields_dest);
		z1.SetLength(numfields_dest);
		mactag_z0.resize(numfields_dest);
		mactag_z1.resize(numfields_dest);
		for(int i = 0; i < numfields_dest; ++i){
			int pos = i+1;
			SwitchMod(pos);
			z0[i].SetLength(N);
			z1[i].SetLength(N);
			mactag_z0[i] = new zz_pE[N];
			mactag_z1[i] = new zz_pE[N];

			for(int j = 0; j < N; ++j){
				z0[i][j] = c0[i][j];
				z1[i][j] = c1[i][j];
				mactag_z0[i][j] = mactag_c0[i][j];
				mactag_z1[i][j] = mactag_c1[i][j];
			}
		}
	}

	void verifymsg_ciphertext_modswitch_drop(int numfields, int drop_times, vector<zz_pE*>& mackey_c0, vector<zz_pE*>& mackey_c1, vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1){
		int numfields_dest = numfields - drop_times;
		mackey_z0.resize(numfields_dest);
		mackey_z1.resize(numfields_dest);
		for(int i = 0; i < numfields_dest; ++i){
			int pos = i+1;
			SwitchMod(pos);
			mackey_z0[i] = new zz_pE[N];
			mackey_z1[i] = new zz_pE[N];

			for(int j = 0; j < N; ++j){
				mackey_z0[i][j] = mackey_c0[i][j];
				mackey_z1[i][j] = mackey_c1[i][j];
			}
		}
	}

	void provemsg_ciphertext_modswitch_drop_inline(int numfields, int drop_times, vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1){
		int numfields_dest = numfields - drop_times;
		z0.SetLength(numfields_dest);
		z1.SetLength(numfields_dest);
		mactag_z0.resize(numfields_dest);
		mactag_z1.resize(numfields_dest);
	}

	void verifymsg_ciphertext_modswitch_drop_inline(int numfields, int drop_times, vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1){
		int numfields_dest = numfields - drop_times;
		mackey_z0.resize(numfields_dest);
		mackey_z1.resize(numfields_dest);
	}


	// given a ciphertext (c0, c1)  and a plaintext a, which are over Field[1] x ... x Field[numfields]
	// update (c0,c1) and its MAC tags
	void provemsg_ciphertext_mult_plain(int numfields, vec_vec_zz_p& c0, vec_vec_zz_p& c1, vector<zz_pE*>& mactag_c0, vector<zz_pE*>& mactag_c1, uint64_t* a, vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1){
		
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);

			for(int j = 0; j < N; ++j){
				mul(z0[i][j], c0[i][j], a[i*N+j]);
				mul(z1[i][j], c1[i][j], a[i*N+j]);
				mul(mactag_z0[i][j], mactag_c0[i][j], a[i*N+j]);
				mul(mactag_z1[i][j], mactag_c1[i][j], a[i*N+j]);
			}

		}
	}

	void verifymsg_ciphertext_mult_plain(int numfields, vector<zz_pE*>& mackey_c0, vector<zz_pE*>& mackey_c1, uint64_t* a, vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1){
		
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				mul(mackey_z0[i][j], mackey_c0[i][j], a[i*N+j]);
				mul(mackey_z1[i][j], mackey_c1[i][j], a[i*N+j]);
			}
		}
	}

	void provemsg_ciphertext_add(int numfields, vec_vec_zz_p& a0, vec_vec_zz_p& a1, vector<zz_pE*>& mactag_a0, vector<zz_pE*>& mactag_a1, vec_vec_zz_p& b0, vec_vec_zz_p& b1, vector<zz_pE*>& mactag_b0, vector<zz_pE*>& mactag_b1, 
								vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1){
		
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				add(z0[i][j], a0[i][j], b0[i][j]);
				add(z1[i][j], a1[i][j], b1[i][j]);
				add(mactag_z0[i][j], mactag_a0[i][j], mactag_b0[i][j]);
				add(mactag_z1[i][j], mactag_a1[i][j], mactag_b1[i][j]);
			}
		}
	}

	void verifymsg_ciphertext_add(int numfields, vector<zz_pE*>& mackey_a0, vector<zz_pE*>& mackey_a1, vector<zz_pE*>& mackey_b0, vector<zz_pE*>& mackey_b1, vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1){
		
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				add(mackey_z0[i][j], mackey_a0[i][j], mackey_b0[i][j]);
				add(mackey_z1[i][j], mackey_a1[i][j], mackey_b1[i][j]);
			}
		}
	}

	void provemsg_ciphertext_sub(int numfields, vec_vec_zz_p& a0, vec_vec_zz_p& a1, vector<zz_pE*>& mactag_a0, vector<zz_pE*>& mactag_a1, vec_vec_zz_p& b0, vec_vec_zz_p& b1, vector<zz_pE*>& mactag_b0, vector<zz_pE*>& mactag_b1, 
								vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1){
		
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				sub(z0[i][j], a0[i][j], b0[i][j]);
				sub(z1[i][j], a1[i][j], b1[i][j]);
				sub(mactag_z0[i][j], mactag_a0[i][j], mactag_b0[i][j]);
				sub(mactag_z1[i][j], mactag_a1[i][j], mactag_b1[i][j]);
			}
		}
	}

	void verifymsg_ciphertext_sub(int numfields, vector<zz_pE*>& mackey_a0, vector<zz_pE*>& mackey_a1, vector<zz_pE*>& mackey_b0, vector<zz_pE*>& mackey_b1, vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1){
		
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				sub(mackey_z0[i][j], mackey_a0[i][j], mackey_b0[i][j]);
				sub(mackey_z1[i][j], mackey_a1[i][j], mackey_b1[i][j]);
			}
		}
	}

	// the results were stored in z0,z1, mactag_z0, mactag_z1
	void provemsg_ciphertext_add_inline(int numfields, vec_vec_zz_p& a0, vec_vec_zz_p& a1, vector<zz_pE*>& mactag_a0, vector<zz_pE*>& mactag_a1,  
								vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1){
		
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				add(z0[i][j], a0[i][j], z0[i][j]);
				add(z1[i][j], a1[i][j], z1[i][j]);
				add(mactag_z0[i][j], mactag_a0[i][j], mactag_z0[i][j]);
				add(mactag_z1[i][j], mactag_a1[i][j], mactag_z1[i][j]);
			}
		}
	}

	void verifymsg_ciphertext_add_inline(int numfields, vector<zz_pE*>& mackey_a0, vector<zz_pE*>& mackey_a1, vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1){
		
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				add(mackey_z0[i][j], mackey_a0[i][j], mackey_z0[i][j]);
				add(mackey_z1[i][j], mackey_a1[i][j], mackey_z1[i][j]);
			}
		}
	}

	// the results were stored in z0,z1, mactag_z0, mactag_z1
	void provemsg_ciphertext_sub_inline(int numfields, vec_vec_zz_p& a0, vec_vec_zz_p& a1, vector<zz_pE*>& mactag_a0, vector<zz_pE*>& mactag_a1,  
								vec_vec_zz_p& z0, vec_vec_zz_p& z1, vector<zz_pE*>& mactag_z0, vector<zz_pE*>& mactag_z1){
		
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				sub(z0[i][j], a0[i][j], z0[i][j]);
				sub(z1[i][j], a1[i][j], z1[i][j]);
				sub(mactag_z0[i][j], mactag_a0[i][j], mactag_z0[i][j]);
				sub(mactag_z1[i][j], mactag_a1[i][j], mactag_z1[i][j]);
			}
		}
	}

	void verifymsg_ciphertext_sub_inline(int numfields, vector<zz_pE*>& mackey_a0, vector<zz_pE*>& mackey_a1, vector<zz_pE*>& mackey_z0, vector<zz_pE*>& mackey_z1){
		
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				sub(mackey_z0[i][j], mackey_a0[i][j], mackey_z0[i][j]);
				sub(mackey_z1[i][j], mackey_a1[i][j], mackey_z1[i][j]);
			}
		}
	}

	// results restored in z0
	// mactag remains the same; so mactags are not included in inputs
	void provemsg_ciphertext_add_plain_inline(int numfields, uint64_t* a,  vec_vec_zz_p& z0){
		
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				add(z0[i][j], a[i*N+j], z0[i][j]);
			}
		}
	}

	void verifymsg_ciphertext_add_plain_inline(int numfields, uint64_t* a,  vector<zz_pE*>& mackey_z0){
		
		zz_pE temp;
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				mul(temp, a[i*N+j], Delta[pos]);
				add(mackey_z0[i][j], temp, mackey_z0[i][j]);
			}
		}
	}

	// results restored in z0
	// mactag remains the same; so mactags are not included in inputs
	void provemsg_ciphertext_sub_plain_inline(int numfields, uint64_t* a,  vec_vec_zz_p& z0){
		
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				sub(z0[i][j], a[i*N+j], z0[i][j]);
			}
		}
	}

	void verifymsg_ciphertext_sub_plain_inline(int numfields, uint64_t* a,  vector<zz_pE*>& mackey_z0){
		
		zz_pE temp;
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				mul(temp, a[i*N+j], Delta[pos]);
				sub(mackey_z0[i][j], temp, mackey_z0[i][j]);
			}
		}
	}

	// in BGV, the plain is not in NTT form
	void provemsg_BGV_add_plain_inline(int numfields, Plaintext& plain, uint64_t correction_factor, Evaluator& eval, parms_id_type& parmid, vec_vec_zz_p& z0){
		
		// step1: plain_copy = plain * correction_factor and transform plain_copy into NTT form
		Plaintext plain_copy = plain;
		auto data1 = plain_copy.data();
		auto data0 = plain.data();
		zz_p temp;
		SwitchMod(NumFields-1);
		for(int i = 0; i < plain.coeff_count(); ++i){
			temp = data0[i];
			mul(temp, temp, correction_factor);
			data1[i] = temp.LoopHole();
		}
        //seal::util::multiply_poly_scalar_coeffmod(plain.data(), plain.coeff_count(), correction_factor, parms.plain_modulus(), plain_copy.data());
		eval.transform_to_ntt_inplace(plain_copy, parmid);
		
		auto a = plain_copy.data();
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				add(z0[i][j], a[i*N+j], z0[i][j]);
			}
		}
	}

	void verifymsg_BGV_add_plain_inline(int numfields, Plaintext& plain, uint64_t correction_factor, Evaluator& eval, parms_id_type& parmid, vector<zz_pE*>& mackey_z0){
		
		// step1: plain_copy = plain * correction_factor and transform plain_copy into NTT form
		Plaintext plain_copy = plain;
		auto data1 = plain_copy.data();
		auto data0 = plain.data();
		zz_p temp;
		SwitchMod(NumFields-1);
		for(int i = 0; i < plain.coeff_count(); ++i){
			temp = data0[i];
			mul(temp, temp, correction_factor);
			data1[i] = temp.LoopHole();
		}
        //seal::util::multiply_poly_scalar_coeffmod(plain.data(), plain.coeff_count(), correction_factor, parms.plain_modulus(), plain_copy.data());
		eval.transform_to_ntt_inplace(plain_copy, parmid);
		
		auto a = plain_copy.data();
		zz_pE keytemp;
		for(int i = 0; i < numfields; ++i){
			int pos = i+1;
			SwitchMod(pos);
	
			for(int j = 0; j < N; ++j){
				mul(keytemp, a[i*N+j], Delta[pos]);
				add(mackey_z0[i][j], keytemp, mackey_z0[i][j]);
			}
		}
	}

	/***************************************************************

          				Helper functions

	****************************************************************/
	// switch modulus
	void SwitchMod(int mod_pos){
		if(mod_pos != CurPos){
			pc[mod_pos]->restore();
			pec[mod_pos]->restore();

			CurPos = mod_pos;
		}		
	}

	// when time matters, using the following functions which returns points
	void provemsg_Auth(int numfields, size_t* coe, vec_vec_zz_p& msg_delta, vec_vec_zz_p& msg_field, vector<zz_pE*>& mactag_ptr){
		
		//auto t_s = chrono::high_resolution_clock::now();
		
		msg_delta.SetLength(numfields);

		msg_field.SetLength(numfields);
		mactag_ptr.resize(numfields);
		for(int i = 0; i < numfields; ++i){
			int fieldindex = i+1;

			SwitchMod(fieldindex);
			msg_field[i].SetLength(N);
			msg_delta[i].SetLength(N);

			assert(RVOLEconsumed_prove[fieldindex] + N <= NumRVOLE[fieldindex]);
			for(int j = 0; j < N; ++j){
				msg_field[i][j] = coe[i*N+j];
				sub(msg_delta[i][j], msg_field[i][j], value_RVOLE[fieldindex][RVOLEconsumed_prove[fieldindex]+j]);
			}

			zz_pE* tag_ptr = &MacTag_RVOLE[fieldindex][RVOLEconsumed_prove[fieldindex]];
			mactag_ptr[i] = tag_ptr;
			RVOLEconsumed_prove[fieldindex] += N;
		}

	}

	void provemsg_Auth(int pos, uint64_t* msg_ptr, vec_zz_p& msg_delta, zz_pE*& mactag_ptr, int length){
		//auto t_s = chrono::high_resolution_clock::now();
		SwitchMod(pos);
		
		msg_delta.SetLength(length);

		assert(RVOLEconsumed_prove[pos] + length <= NumRVOLE[pos]);
		
		for(int i = 0; i < length; ++i){
			sub(msg_delta[i], msg_ptr[i], value_RVOLE[pos][RVOLEconsumed_prove[pos]+i]);
		}

		
		mactag_ptr = &MacTag_RVOLE[pos][RVOLEconsumed_prove[pos]];
		RVOLEconsumed_prove[pos] += length;
	}

	void provemsg_Auth(int pos, vec_zz_p& msg, vec_zz_p& msg_delta, zz_pE*& mactag_ptr, int length){
		
		//auto t_s = chrono::high_resolution_clock::now();
		SwitchMod(pos);
		
		msg_delta.SetLength(length);

		assert(RVOLEconsumed_prove[pos] + length <= NumRVOLE[pos]);
		for(int i = 0; i < length; ++i){
			sub(msg_delta[i], msg[i], value_RVOLE[pos][RVOLEconsumed_prove[pos]+i]);
		}

		mactag_ptr = &MacTag_RVOLE[pos][RVOLEconsumed_prove[pos]];

		RVOLEconsumed_prove[pos] += length;

	}

	void verifymsg_Auth(int numfields, const vec_vec_zz_p& proofs, vector<zz_pE*>& mackey_ptr){	
		mackey_ptr.resize(numfields);

		zz_pE tmp;
		for(int i = 0; i < numfields; ++i){
			int fieldindex = i+1;  // Field[0] refers to scaling field; Field[1],...,Field[NumFields] refer to mod fields

			SwitchMod(fieldindex);
			
			assert(RVOLEconsumed_verify[fieldindex] + N <= NumRVOLE[fieldindex]);
			for(int j = 0; j < N; ++j){
				mul(tmp, proofs[i][j], Delta[fieldindex]);
				add(MacKey_RVOLE[fieldindex][RVOLEconsumed_verify[fieldindex]+j], tmp, MacKey_RVOLE[fieldindex][RVOLEconsumed_verify[fieldindex]+j]);

			}
			zz_pE* key_ptr = &MacKey_RVOLE[fieldindex][RVOLEconsumed_verify[fieldindex]];
			mackey_ptr[i] = key_ptr;
			RVOLEconsumed_verify[fieldindex] += N;
		}
	}

	void verifymsg_Auth(int pos, const vec_zz_p& proofs_delta, zz_pE*& mackey_ptr, int length){
		SwitchMod(pos);
		zz_pE tmp;
		assert(RVOLEconsumed_verify[pos] + length <= NumRVOLE[pos]);
		for(int i = 0; i < length; ++i){
			mul(tmp, proofs_delta[i], Delta[pos]);
			add(MacKey_RVOLE[pos][RVOLEconsumed_verify[pos]+i], tmp, MacKey_RVOLE[pos][RVOLEconsumed_verify[pos]+i]);
		}
		mackey_ptr = &MacKey_RVOLE[pos][RVOLEconsumed_verify[pos]];
		RVOLEconsumed_verify[pos] += length;
	}



	// compute z = x*y over Field[pos]
	void multiply_vec(int pos, const vec_zz_p& x, const vec_zz_p& y, vec_zz_p& z, int length){
		SwitchMod(pos);
		z.SetLength(length);

		for(int i = 0; i < length; ++i){
			mul(z[i], x[i], y[i]);
		}
	}

	void multiply_vec(int pos, vec_zz_p& x, uint64_t* y, vec_zz_p& z, int length){
		SwitchMod(pos);
		z.SetLength(length);

		for(int i = 0; i < length; ++i){
			mul(z[i], x[i], y[i]);
		}
	}

	inline void multiply_vec(int pos, uint64_t* x, vec_zz_p& y, vec_zz_p& z, int length){
		multiply_vec(pos, y, x, z, N);
	}


	// compute z = x*y, x and z are over extension field
	void multiply_vec(int pos, const vec_zz_pE& x, const vec_zz_p& y, vec_zz_pE& z, int length){
		SwitchMod(pos);

		z.SetLength(length);
		for(int i = 0; i < length; ++i){
			mul(z[i], x[i], y[i]);
		}
	}

	inline void multiply_vec(int pos, const vec_zz_p& x, const vec_zz_pE& y, vec_zz_pE& z, int length){
		multiply_vec(pos, y, x, z, length);
	}

	void multiply_vec(int pos, zz_pE* x, uint64_t* y, vec_zz_pE& z, int length){
		SwitchMod(pos);

		z.SetLength(length);
		for(int i = 0; i < length; ++i){
			mul(z[i], x[i], y[i]);
		}
	}

	inline void multiply_vec(int pos, uint64_t* x, zz_pE* y, vec_zz_pE& z, int length){
		multiply_vec(pos, y, x, z,N);
	}

	// update x: x[i] = x[i]*y[i]
	void multiply_vec(int pos, zz_pE* x, uint64_t* y, int length){
		SwitchMod(pos);

		for(int i = 0; i < length; ++i){
			mul(x[i], x[i], y[i]);
		}
	}

	bool check_mult(int pos, zz_pE A0, zz_pE A1, zz_pE B){
		SwitchMod(pos);

		zz_pE temp;
		mul(temp, A1, Delta[pos]);
		add(temp, temp, A0);
		sub(temp, temp, B);
		if(IsZero(temp))
			return true;
		else
			return false;
	}

	void compute_bit_reversed_table(int length){
		int num = length-1;
		size_t count = 0;
		while(num > 0){
			count++;
			num = num >> 1;
		}
		bit_reverse_table[0] = 0;
		for(int i = 1; i < length; ++i){
			int a = i;
			bitset<20> binary(a);

			for(int j = 0; j < count/2; j++){
				bool tmp = binary[j];
				binary[j] = binary[count-j-1];
				binary[count-j-1] = tmp;
			}

			bit_reverse_table[i] = binary.to_ulong();
		}
	}

	void nttvalue_gen(unsigned char* prgseed, int length_seed){
		if(nttflag)
			return;
		SetSeed(prgseed, length_seed);
		vec_zz_p chi[NumFields];
		for(int i = 0; i < NumFields; ++i){
			if(scheme_id == 1 and i == NumFields-1){ // in BGV, NTT over plain modulus is not needed
				continue;
			}
			SwitchMod(i);

			int num_rep;
			int field_bitcount = Fields_bitcount[i];
			int N_bitcount = (int)(log2(N));
			field_bitcount -= N_bitcount;
			num_rep = csp/field_bitcount;
			if(num_rep * field_bitcount < csp)
				num_rep++;
			
			ntt_num_rep[i] = num_rep;

			random(chi[i], num_rep);
			chi_vec[i].SetLength(num_rep);
			LagCoe_vec[i].SetLength(num_rep);
			for(int j = 0; j < num_rep; ++j){
				chi_vec[i][j] = PowerChi(i, chi[i][j], N);
				LagCoe_vec[i][j] = getLagCoe(i, chi[i][j]);
			}
		}
		nttflag = true;
	}

	size_t get_index_from_elt(uint32_t galois_elt){
		return seal::util::safe_cast<std::size_t>((galois_elt - 1) >> 1);
	}

	void generate_permutation_table(uint32_t galois_elt, size_t index){
		if(permutation_flag[index])
			return;
		
		permutation_table[index].resize(N);

		uint32_t N_minus_one = seal::util::safe_cast<uint32_t>(N) - 1;
		for (size_t i = N; i < N << 1; i++)
		{
			uint32_t reversed = seal::util::reverse_bits<uint32_t>(seal::util::safe_cast<uint32_t>(i), N_bitcount + 1);
			uint64_t index_raw = (static_cast<uint64_t>(galois_elt) * static_cast<uint64_t>(reversed)) >> 1;
			index_raw &= static_cast<uint64_t>(N_minus_one);
			permutation_table[index][i-N] = seal::util::reverse_bits<uint32_t>(static_cast<uint32_t>(index_raw), N_bitcount);
		}
		permutation_flag[index] = true;
	}

	void merge_proofs(proofs& proof){

		// merge multiplication proofs
		for(int i = 0; i < NumFields; ++i){
			SwitchMod(i);
			add(proof.proofs_mult_A0[i], proof.proofs_mult_A0[i], MacTag_mask[i]);
			add(proof.proofs_mult_A1[i], proof.proofs_mult_A1[i], value_mask[i]);
		}

		proof.proofs_andgates[0] = proof.proofs_andgates[0] ^ MacTag_mask_binary[0];
		proof.proofs_andgates[1] = proof.proofs_andgates[1] ^ value_mask_binary[0];

		// use batch-open technique to merge NTT proofs
		int proofs_ntt_size = 0;
		for(int i = 0; i < NumFields; ++i){
			int length = proof.proofs_NTT[i].length();
			for(int j = 0; j < length; ++j){
				proofs_ntt_size += proof.proofs_NTT[i][j]._zz_pE__rep.rep.length();
			}
		}
		if(proofs_ntt_size > 0){
			long proofs_ntt_data[proofs_ntt_size];
			int ptr = 0;
			for(int i = 0; i < NumFields; ++i){
				SwitchMod(i);
				int length = proof.proofs_NTT[i].length();
				for(int j = 0; j < length; ++j){
					auto tmp = proof.proofs_NTT[i][j]._zz_pE__rep.rep;
					for(int k = 0; k < tmp.length(); ++k){
						proofs_ntt_data[ptr] = tmp[k].LoopHole();
						ptr++;
					}
				}
			}
			Hash::hash_once(proof.proofs_ntt_digest, proofs_ntt_data, sizeof(proofs_ntt_data));
		}

		// use batch-open technique to merge MOD proofs
		int proofs_mod_size = 0;
		for(int i = 0; i < NumFields; ++i){
			int length = proof.proofs_MOD_mactag[i].length();
			for(int j = 0; j < length; ++j){
				proofs_mod_size += proof.proofs_MOD_mactag[i][j]._zz_pE__rep.rep.length();
			}
		}
		if(proofs_mod_size > 0){
			long proofs_mod_data[proofs_mod_size];
			int ptr = 0;
			for(int i = 0; i < NumFields; ++i){
				SwitchMod(i);
				int length = proof.proofs_MOD_mactag[i].length();
				for(int j = 0; j < length; ++j){
					auto tmp = proof.proofs_MOD_mactag[i][j]._zz_pE__rep.rep;
					for(int k = 0; k < tmp.length(); ++k){
						proofs_mod_data[ptr] = tmp[k].LoopHole();
						ptr++;
					}
				}
			}
			Hash::hash_once(proof.proofs_mod_digest, proofs_mod_data, sizeof(proofs_mod_data));
		}

		proof.ifmerged = true;
	}

	void check_merged_proof(vproofs& vproof, proofs& proof){
		assert(proof.ifmerged);
		// check multiplication proofs
		for(int i = 0; i < NumFields; ++i){
			SwitchMod(i);
			add(vproof.vproofs_mult_B[i], vproof.vproofs_mult_B[i], MacKey_mask[i]);
			if(!check_mult(i, proof.proofs_mult_A0[i], proof.proofs_mult_A1[i], vproof.vproofs_mult_B[i])){
				cout << "VOLE-ZK for multiplication fails over Field[" << i <<"]\n"; 
			}
		}
		vproof.vproofs_andgates = vproof.vproofs_andgates ^ MacKey_mask_binary[0];
		block temp_block;
		gfmul(proof.proofs_andgates[1], Delta_binary, &temp_block);
		temp_block = temp_block ^ proof.proofs_andgates[0];
		if(!cmpBlock(&temp_block, &vproof.vproofs_andgates, 1)){
			cout << "VOLE-ZK for multiplication fails over binary field!" << endl;
		}


		// check NTT proofs
		int vproofs_ntt_size = 0;
		for(int i = 0; i < NumFields; ++i){
			int length = vproof.vproofs_NTT[i].length();
			for(int j = 0; j < length; ++j){
				vproofs_ntt_size += vproof.vproofs_NTT[i][j]._zz_pE__rep.rep.length();
			}
		}
		if(vproofs_ntt_size > 0){
			long vproofs_ntt_data[vproofs_ntt_size];
			int ptr = 0;
			for(int i = 0; i < NumFields; ++i){
				SwitchMod(i);
				int length = vproof.vproofs_NTT[i].length();
				for(int j = 0; j < length; ++j){
					auto tmp = vproof.vproofs_NTT[i][j]._zz_pE__rep.rep;
					for(int k = 0; k < tmp.length(); ++k){
						vproofs_ntt_data[ptr] = tmp[k].LoopHole();
						ptr++;
					}
				}
			}
			Hash::hash_once(vproof.vproofs_ntt_digest, vproofs_ntt_data, sizeof(vproofs_ntt_data));
			
			bool flag = true;
			for(int i = 0; i < 32; ++i){
				if(proof.proofs_ntt_digest[i] != vproof.vproofs_ntt_digest[i])
					flag = false; 
			}
			if (!flag)
				cout << "VOLE-ZK for NTT fails\n";

		}

		// check mod proofs
		int vproofs_mod_size = 0;
		for(int i = 0; i < NumFields; ++i){
			SwitchMod(i);
			int proof_mod_length = vproof.vproofs_MOD_mackey[i].length();
			zz_pE tmp;
			for(int j = 0; j < proof_mod_length; ++j){
				vproofs_mod_size += vproof.vproofs_MOD_mackey[i][j]._zz_pE__rep.rep.length();
				mul(tmp, proof.proofs_MOD_value[i][j], Delta[i]);
				sub(vproof.vproofs_MOD_mackey[i][j], vproof.vproofs_MOD_mackey[i][j], tmp);
			}
		}
		if(vproofs_mod_size > 0){
			long vproofs_mod_data[vproofs_mod_size];
			int ptr = 0;
			for(int i = 0; i < NumFields; ++i){
				SwitchMod(i);
				int length = vproof.vproofs_MOD_mackey[i].length();
				for(int j = 0; j < length; ++j){
					auto tmp = vproof.vproofs_MOD_mackey[i][j]._zz_pE__rep.rep;
					for(int k = 0; k < tmp.length(); ++k){
						vproofs_mod_data[ptr] = tmp[k].LoopHole();
						ptr++;
					}
				}
			}
			Hash::hash_once(vproof.vproofs_mod_digest, vproofs_mod_data, sizeof(vproofs_mod_data));

			bool flag = true;
			for(int i = 0; i < 32; ++i){
				if(proof.proofs_mod_digest[i] != vproof.vproofs_mod_digest[i]){
					flag = false; 
				}
			}
			if (!flag)
				cout << "VOLE-ZK for MOD fails\n";
		}
		
	}


	/***************************************************************

          				Debug Functions

	****************************************************************/
	bool check_sVOLE(int pos, vec_zz_p& value, vec_zz_pE& mac_tag, vec_zz_pE& mac_key, int length){
		SwitchMod(pos);
	
		for(int i = 0; i < length; i++){
			zz_pE temp = mac_tag[i] - mac_key[i] + value[i]*Delta[pos];
			if(!IsZero(temp)){
				return false;
			}
		}
		return true;
	}

	bool check_sVOLE(int pos, zz_p* value, zz_pE* mac_tag, zz_pE* mac_key, int length){
		SwitchMod(pos);
	
		for(int i = 0; i < length; i++){
			zz_pE temp = mac_tag[i] - mac_key[i] + value[i]*Delta[pos];
			if(!IsZero(temp)){
				return false;
			}
		}
		return true;
	}

	bool check_sVOLE(int pos, vec_zz_p& value, zz_pE* mac_tag, zz_pE* mac_key, int length){
		SwitchMod(pos);
	
		for(int i = 0; i < length; i++){
			zz_pE temp = mac_tag[i] - mac_key[i] + value[i]*Delta[pos];
			if(!IsZero(temp)){
				return false;
			}
		}
		return true;
	}

	bool check_sVOLE(int pos, zz_p value, zz_pE mac_tag, zz_pE mac_key){
		SwitchMod(pos);

		zz_pE temp = mac_tag - mac_key + value*Delta[pos];
		if(!IsZero(temp)){
			return false;
		}
		return true;
	}


	void test_for_sealNTT(int pos, vec_zz_p x_coe, vec_zz_p x_ntt, int length){
		SwitchMod(pos);

		assert(length == N);

		zz_pX poly;
		conv(poly, x_coe);
		vec_zz_p eval_res;
		eval_res.SetLength(length);
		eval(eval_res, poly, NTTpoints[pos]);
		for(int i = 0; i < length; ++i){
			int ntt_index = bit_reverse_table[i];
			if(eval_res[ntt_index] != x_ntt[i]){
				cout << "test fails!\n";
				return;
			}
		}
		cout << "test passes!\n";
	}

	void test_for_sealNTT(int pos, uint64_t* x_coe_t, vec_zz_p x_ntt, int length){
		SwitchMod(pos);

		assert(length == N);

		vec_zz_p x_coe;
		x_coe.SetLength(N);
		for(int i = 0; i < N; ++i){
			x_coe[i] = x_coe_t[i];
		}

		zz_pX poly;
		conv(poly, x_coe);
		vec_zz_p eval_res;
		eval_res.SetLength(length);
		eval(eval_res, poly, NTTpoints[pos]);
		for(int i = 0; i < length; ++i){
			int ntt_index = bit_reverse_table[i];
			if(eval_res[ntt_index] != x_ntt[i]){
				cout << "test fails!\n";
				return;
			}
		}
		cout << "test passes!\n";
	}

	bool check_computed_results(int numberfields, uint64_t* seal_results, vec_vec_zz_p& our_results){
		for(int i = 0; i < numberfields; ++i){
			int pos = i+1;
			SwitchMod(pos);

			for(int j = 0; j < N; ++j){
				if(seal_results[i*N+j] != our_results[i][j].LoopHole())
					return false;
			}
		}

		return true;
	}

	void transform(int numberfields, vector<zz_pE*>& ptr, vec_vec_zz_pE& res){
		res.SetLength(numberfields);
		for(int i = 0; i < numberfields; ++i){
			int pos = i+1;
			SwitchMod(pos);

			res[i].SetLength(N);
			for(int j = 0; j < N; ++j){
				res[i][j] = ptr[i][j];
			}
		}
	}
};

