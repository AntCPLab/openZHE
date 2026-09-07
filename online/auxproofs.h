#pragma once

#include "emp-tool/emp-tool.h"
#include <cstdint>
#include <cstring>
#include <NTL/vec_vec_lzz_pE.h>
#include <NTL/lzz_pXFactoring.h>
#include <NTL/lzz_pX.h>

using namespace std;
using namespace emp;
using namespace NTL;

long LengthOfVecVec(vec_vec_zz_p& x){
    long res = 0;
    int length_0 = x.length();
    for(int i = 0; i < length_0; ++i){
        int length_1 = x[i].length();
        res+= length_1;
    }

    return res;
}

long LengthOfVecVecExt(vec_vec_zz_pE& x){
    long res = 0;
    int length_0 = x.length();
   
    for(int i = 0; i < length_0; ++i){
        int length_1 = x[i].length();
        if(length_1 == 0)
            continue;
        auto tmp = x[0][0]._zz_pE__rep.rep.length();
        res += length_1* tmp;
    }

    return res;
}

struct proofs{
    vec_zz_pE proofs_mult_A0, proofs_mult_A1;
    vec_vec_zz_pE proofs_NTT, proofs_MOD_mactag;
    vec_vec_zz_p proofs_MOD_value;
    vector<block> proofs_andgates;
    unsigned char proofs_ntt_digest[32];
    unsigned char proofs_mod_digest[32];
    int NumFields;
    bool ifmerged = false;

    void init(){
        proofs_mult_A0.SetLength(NumFields);
        proofs_mult_A1.SetLength(NumFields);
        proofs_NTT.SetLength(NumFields);
        proofs_MOD_value.SetLength(NumFields);
        proofs_MOD_mactag.SetLength(NumFields);
        proofs_andgates.resize(2);
        proofs_andgates[0] = zero_block;
        proofs_andgates[1] = zero_block;
    }

    long bits(){
        long ans = 0;
        for(int i = 0; i < NumFields; ++i){
            ans += proofs_mult_A0[i]._zz_pE__rep.rep.length();
            ans += proofs_mult_A1[i]._zz_pE__rep.rep.length();
        }
        ans += LengthOfVecVec(proofs_MOD_value);
        ans *= sizeof(long)*8;
        if(!ifmerged){
            ans += LengthOfVecVecExt(proofs_MOD_mactag)*sizeof(long)*8;
            ans += LengthOfVecVecExt(proofs_NTT)*sizeof(long)*8;
        }
        else{
            ans += 2*256;
        }

        return ans;
    }
};

struct vproofs{
    vec_zz_pE vproofs_mult_B;
    vec_vec_zz_pE vproofs_NTT, vproofs_MOD_mackey;
    block vproofs_andgates;
    unsigned char vproofs_ntt_digest[32];
    unsigned char vproofs_mod_digest[32];
    int NumFields;
    bool ifmerged = false;

    void init(){
        vproofs_mult_B.SetLength(NumFields);
        vproofs_NTT.SetLength(NumFields);
        vproofs_MOD_mackey.SetLength(NumFields);
        vproofs_andgates = zero_block;
    }
    
};


struct auxproofs_mult{
    vec_vec_zz_p proofs_delta_d0;
    vec_vec_zz_p proofs_delta_d10;
    vec_vec_zz_p proofs_delta_d11;
    vec_vec_zz_p proofs_delta_d2;

    long bits(){
        long ans = 0;
        ans += LengthOfVecVec(proofs_delta_d0);
        ans += LengthOfVecVec(proofs_delta_d10);
        ans += LengthOfVecVec(proofs_delta_d11);
        ans += LengthOfVecVec(proofs_delta_d2);
        ans *= sizeof(long)*8;
        return ans;
    }
};

struct auxproofs_BGV_ms{
    vec_zz_p proofs_delta_last0_coe;
    vec_zz_p proofs_delta_last1_coe;
    vec_zz_p proofs_delta_neg_c0_last_mod_t;
    vec_zz_p proofs_delta_neg_c1_last_mod_t;
    vec_vec_zz_p proofs_delta_delta0_mod_qi;
    vec_vec_zz_p proofs_delta_delta1_mod_qi;
    vec_vec_zz_p proofs_delta_last0_coe_mod_qi;
    vec_vec_zz_p proofs_delta_last1_coe_mod_qi;
    vec_vec_zz_p proofs_delta_z0_ntt; 
    vec_vec_zz_p proofs_delta_z1_ntt;

    long bits(){
        long ans = 0;
        ans += proofs_delta_last0_coe.length();
        ans += proofs_delta_last1_coe.length();
        ans += proofs_delta_neg_c0_last_mod_t.length();
        ans += proofs_delta_neg_c1_last_mod_t.length();
        ans += LengthOfVecVec(proofs_delta_delta0_mod_qi);
        ans += LengthOfVecVec(proofs_delta_delta1_mod_qi);
        ans += LengthOfVecVec(proofs_delta_last0_coe_mod_qi);
        ans += LengthOfVecVec(proofs_delta_last1_coe_mod_qi);
        ans += LengthOfVecVec(proofs_delta_z0_ntt);
        ans += LengthOfVecVec(proofs_delta_z1_ntt);

        ans *= sizeof(long)*8;
        return ans;
    }
};

struct auxproofs_ms{
    vec_zz_p proofs_delta_last0_coe;
    vec_zz_p proofs_delta_last1_coe;
    vec_vec_zz_p proofs_delta_u0; 
    vec_vec_zz_p proofs_delta_u1; 
    vec_vec_zz_p proofs_delta_u0_ntt; 
    vec_vec_zz_p proofs_delta_u1_ntt;

    long bits(){
        long ans = 0;
        ans += LengthOfVecVec(proofs_delta_u0);
        ans += LengthOfVecVec(proofs_delta_u1);
        ans += LengthOfVecVec(proofs_delta_u0_ntt);
        ans += LengthOfVecVec(proofs_delta_u1_ntt);
        ans += proofs_delta_last0_coe.length();
        ans += proofs_delta_last1_coe.length();

        ans *= sizeof(long)*8;
        return ans;
    }
};

struct auxproofs_ks{
    auxproofs_ms proofs_ms;
    vec_vec_zz_p proofs_delta_c1_INTT;
    vec_vec_zz_p* proofs_delta_h_coe_mod; 
    vec_vec_zz_p* proofs_delta_h_ntt;
    int m = 1;

    void init(){
        proofs_delta_h_coe_mod = new vec_vec_zz_p[m];
        proofs_delta_h_ntt = new vec_vec_zz_p[m];
    }

    long bits(){
        long ms_ans = proofs_ms.bits();

        long ks_ans = 0;
        for(int i = 0; i < m; ++i){
            ks_ans += LengthOfVecVec(proofs_delta_h_coe_mod[i]);
            ks_ans += LengthOfVecVec(proofs_delta_h_ntt[i]);
        }
        ks_ans += LengthOfVecVec(proofs_delta_c1_INTT);
        ks_ans *= sizeof(long)*8;

        return ms_ans+ks_ans;
    }
};

struct auxproofs_BGV_ks{
    auxproofs_BGV_ms proofs_ms;
    vec_vec_zz_p proofs_delta_c1_INTT;
    vec_vec_zz_p* proofs_delta_h_coe_mod; 
    vec_vec_zz_p* proofs_delta_h_ntt;
    int m = 1;

    void init(){
        proofs_delta_h_coe_mod = new vec_vec_zz_p[m];
        proofs_delta_h_ntt = new vec_vec_zz_p[m];
    }

    long bits(){
        long ms_ans = proofs_ms.bits();

        long ks_ans = 0;
        for(int i = 0; i < m; ++i){
            ks_ans += LengthOfVecVec(proofs_delta_h_coe_mod[i]);
            ks_ans += LengthOfVecVec(proofs_delta_h_ntt[i]);
        }
        ks_ans += LengthOfVecVec(proofs_delta_c1_INTT);
        ks_ans *= sizeof(long)*8;

        return ms_ans+ks_ans;
    }
};

struct auxproofs_mod{
    vec_zz_p open_mask_x_pos;
    vec_zz_pE open_mactag_mask_x_pos;
    vector<bool> open_c;
    vector<block> open_mactag_c;
    vec_vec_zz_p proofs_delta_mult;
    vector<vector<bool>> proofs_delta_andgates;
    vec_vec_zz_pE open_mactag_h;

    long bits(){
        long ans = 0;

        ans += open_mask_x_pos.length()* 8 * sizeof(long);
        ans += open_mactag_mask_x_pos.length()* 8 * sizeof(long) * open_mactag_mask_x_pos[0]._zz_pE__rep.rep.length();
        ans += open_c.size();
        ans += LengthOfVecVec(proofs_delta_mult) * sizeof(long) * 8;
        for(int i = 0; i < proofs_delta_andgates.size(); ++i){
            ans += proofs_delta_andgates[i].size();
        }
        // open_mactag_c and open_mactag_h can be compressed via CheckZero

        return ans;
    }
};
