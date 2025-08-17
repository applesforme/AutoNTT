#include <iostream>
#include "ntt.h"

void reduce(Data coeff, Data tw_factor, Data &remainder){
#pragma HLS INLINE

	Data q = MOD;
	Data2 odd_cast = coeff;
	Data2 tw_factor_cast = tw_factor;

	Data2 z = odd_cast * tw_factor_cast;

#ifdef USE_Q12289 //Data is 14b

	// max(c) = 19 (maximum 5 bits are needed)
	ap_uint<5> c = z.range(27, 26) + z.range(25, 24) + z.range(23, 22)
		+ z.range(21, 20) + z.range(19, 18) + z.range(17, 16)
		+ z.range(15, 14);

	// max(d) = 14??h2FFF (max 14 bits are needed)
	ap_uint<14> d = z.range(27, 26) + z.range(27, 24) + z.range(27, 22)
		+ z.range(27, 20) + z.range(27, 18) + z.range(27, 16)
		+ z.range(27, 14);

	// max(e) = 6 (max 3 bits are needed)
	ap_uint<3> e = c.range(1, 0) + c.range(3, 2) + c[4];

	ap_uint<16> f = (ap_uint<16>) (e[2] + e.range(1, 0)) << 12;
	f = f -(e[2]+ c[4] + c.range(4, 2));

	ap_uint<14> g = z.range(13, 0);

        Data q_temp = (g > q) ? q : (Data)0;

	// Calculate y
	ap_uint<16> y = f + g - q_temp;

#elif defined(USE_Q8380417) //Data is 23b

	// c = z[45:43} + z[42:33} + z[32:23], max(c) = 2052 (12-bit integer)
	ap_uint<12> c = z.range(45, 43) + z.range(42, 33) + z.range(32, 23);
	// max(d) = 8380415 (23-bit integer)
	ap_uint<23> d = z.range(45, 43) + z.range(45, 33) + z.range(45, 23);

	// max(e) = 1024 (max 11 bits are needed)
	ap_uint<11> e = c.range(11, 10) + c.range(9, 0);


	// f is less than q
	ap_uint<23> f = (ap_uint<23>) (e[10] + e.range(9, 0)) << 13;
	f = f -(e[10]+ c.range(11, 10));

	// g could be bigger than q (23-bit integer) 
	ap_uint<23> g = z.range(22, 0);

        Data q_temp = (g > q) ? q : (Data)0;

	// Calculate y
	ap_uint<32> y = f + g - q_temp;

#elif defined(USE_Q3221225473) //Data is 32b

	// max(c) = 46 (6-bit integer)
	ap_uint<6> c = 	z.range(63, 62) + z.range(61, 60) + z.range(59, 58) + z.range(57, 56)
					+ z.range(55, 54) + z.range(53, 52) + z.range(51, 50) + z.range(49, 48)
					+ z.range(47, 46) + z.range(45, 44) + z.range(43, 42) + z.range(41, 40)
					+ z.range(39, 38) + z.range(37, 36) + z.range(35, 34) + z.range(33, 32);
	
	// max(d) = 8380415 (32-bit integer)
	ap_uint<32> d = z.range(63, 62) + z.range(63, 60) + z.range(63, 58) + z.range(63, 56)
					+ z.range(63, 54) + z.range(63, 52) + z.range(63, 50) + z.range(63, 48)
					+ z.range(63, 46) + z.range(63, 44) + z.range(63, 42) + z.range(63, 40)
					+ z.range(63, 38) + z.range(63, 36) + z.range(63, 34) + z.range(63, 32);

	// max(e) = 7 (max 3 bits are needed)
	ap_uint<3> e = c.range(5, 4) + c.range(3, 2) + c.range(1, 0);

	// max(f) = 4 (3-bit integer)
	ap_uint<3> f = e[2] + e.range(1, 0);

	// max(f[2] + f.range(1, 0)) = 3 -> g is less than q
	ap_uint<32> g = (ap_uint<32>) (f[2] + f.range(1, 0)) << 30 ;
	
	g = g -(f[2] + e[2] + c.range(5, 4) + c.range(5, 2));

	// h could be bigger than q (23-bit integer) 
	ap_uint<32> h = z.range(31, 0);

        Data q_temp = (h > q) ? q : (Data)0;

	// Calculate y
	ap_uint<33> y = g + h - q_temp;

#else
	#error "One of USE_Q12289, USE_Q8380417, or USE_Q3221225473 must be defined."
#endif

        Data q_temp2 = (y > q) ? q : (Data)0;
	y = y - q_temp2;

        Data q_temp3 = (y < d) ? q : (Data)0;
	y = y + q_temp3 - d;

	remainder =  static_cast<Data>(y);
}

void butterfly(Data even, Data odd, Data tw_factor, Data *out_even, Data* out_odd) {
#pragma HLS INLINE

	ap_uint<K+2> mod = MOD;

	Data reduced;
	reduce(odd, tw_factor, reduced);

	ap_int<K+2> coeff_even = (ap_int<K+2>) even + (ap_int<K+2>) reduced;
	ap_int<K+2> coeff_odd  = (ap_int<K+2>) even - (ap_int<K+2>) reduced;

	ap_int<K+2> out0 = (coeff_even >= mod) ? (ap_int<K+2>) (coeff_even - mod): coeff_even;
	ap_int<K+2> out1 = (coeff_odd < 0)     ? (ap_int<K+2>) (coeff_odd + mod) : coeff_odd;

	// Cast the results to the correct width so that both branches are the same type
	*out_even = static_cast<Data>(out0);
	*out_odd  = static_cast<Data>(out1);
}


void bf_unit(const int stage, const int bf_id, tapa::istream<Data>& input_stream0, tapa::istream<Data>& input_stream1, tapa::ostream<Data>& output_stream0, tapa::ostream<Data>& output_stream1)
{
	const int stage_shift = stage + 1;
	const int shift = num_l_stage - stage_shift;
	const ap_uint<logDEPTH> mask = (1<<shift) -1;

	// memory for entry with EVEN indices
	Data mem0[DEPTH/2]; 
	Data mem1[DEPTH/2];
#pragma HLS bind_storage variable=mem0 type=RAM_S2P impl=lutram 
#pragma HLS bind_storage variable=mem1 type=RAM_S2P impl=lutram 

	// memory for entry with ODD indices
	Data mem2[DEPTH/2]; 
	Data mem3[DEPTH/2];
#pragma HLS bind_storage variable=mem2 type=RAM_S2P impl=lutram 
#pragma HLS bind_storage variable=mem3 type=RAM_S2P impl=lutram 

	//memory read/write data count
	ap_uint<logDEPTH> read_idx = 0;     
	ap_uint<logDEPTH> write_idx = 0;     

	ap_uint<logDEPTH> read_limit = 0;     
	ap_uint<logDEPTH> write_limit = 0;     
	bool set_read_limit = 0;
	bool set_write_limit = 0;
	bool mem_empty = true;

BF_UNIT_LOOP:
	for(;;){
#pragma HLS pipeline II = 1
#pragma HLS dependence variable=mem0 type=inter false
#pragma HLS dependence variable=mem1 type=inter false
#pragma HLS dependence variable=mem2 type=inter false
#pragma HLS dependence variable=mem3 type=inter false

		// Indexing
		ap_uint<1> read_mem_idx = (read_idx >> shift) % 2;

		ap_uint<logDEPTH> read_upper_addr = (read_idx >> (shift+1)) << (shift);
		ap_uint<logDEPTH> read_lower_addr = (read_idx & mask);
		ap_uint<logDEPTH> raddr = read_upper_addr | read_lower_addr;

		ap_uint<1> write_mem_idx = (write_idx >> shift) % 2;

		ap_uint<logDEPTH> write_upper_addr = (write_idx >> (shift+1)) << (shift);
		ap_uint<logDEPTH> write_lower_addr = (write_idx & mask);
		ap_uint<logDEPTH> waddr = write_upper_addr | write_lower_addr;

		// Safety checks
		bool write_safe = write_limit != write_idx;
		bool read_safe = read_limit != read_idx || mem_empty == true;

		if( set_write_limit == 1 ){
			mem_empty = false;
		}
		else if( set_read_limit == 1 && write_idx == read_idx ){
			mem_empty = true;
		}

		if( set_read_limit == 1 ){
			read_limit = write_idx;	
			read_limit[shift] = 0;
		}
		set_read_limit = 0;

		if( set_write_limit == 1 ){
			write_limit = read_idx;	
			write_limit[shift] = 0;
		}
		set_write_limit = 0;


		if( write_safe == true ){
			Data output_data0;
			Data output_data1;

			if(write_mem_idx == 0){
				output_data0 = mem0[waddr];
				output_data1 = mem2[waddr];
			}
			else{
				output_data0 = mem1[waddr];
				output_data1 = mem3[waddr];
			}

			output_stream0.write(output_data0);
			output_stream1.write(output_data1);

			if(write_mem_idx == 1){    
				set_read_limit = 1;
			}

			write_idx++;
		}

		if( read_safe == true && !input_stream0.empty()&& !input_stream1.empty() ){

			Data in_even = input_stream0.read();
			Data in_odd = input_stream1.read();
	
			Data out_even, out_odd;

			int tw_idx = (((int)read_idx*BU) >> (logN - stage_shift)) + (1<<stage);

			butterfly(in_even, in_odd,  tw_factors[tw_idx], &out_even, &out_odd);

			if(read_mem_idx == 0){    
				mem0[raddr] = out_even;
				mem1[raddr] = out_odd;
			}
			else{
				mem2[raddr] = out_even;
				mem3[raddr] = out_odd;
			}

			if(read_mem_idx == 1){    
				set_write_limit = 1;
			}

			read_idx++;
		}
	}
}

void l_stages(const int stage, tapa::istreams<Data, BU>& input_stream0, tapa::istreams<Data, BU>& input_stream1, tapa::ostreams<Data, BU>& output_stream0, tapa::ostreams<Data, BU>& output_stream1){

	tapa::task()
		.invoke<tapa::detach, BU>(bf_unit, stage, tapa::seq(), input_stream0, input_stream1, output_stream0, output_stream1)
	;
}

void bf_unit_x(const int stage, const int bf_gid, const int bf_gsize, const int bf_lid0, const int bf_lid, tapa::istream<Data>& input_stream0, tapa::istream<Data>& input_stream1, tapa::ostream<Data>& output_stream0, tapa::ostream<Data>& output_stream1)
{
	const int bf_id = (bf_gid << bf_gsize) + bf_lid0 + bf_lid;

	ap_uint<logDEPTH> i = 0;

	for(;;){
#pragma HLS PIPELINE II = 1
		if( !input_stream0.empty() && !input_stream1.empty() ){
			Data in_even = input_stream0.read();
			Data in_odd = input_stream1.read();
		
			Data out_even, out_odd;

			int tw_idx = ((i*BU+bf_id)>>(logN-stage-1)) + (1<<stage);
			butterfly(in_even, in_odd, tw_factors[tw_idx], &out_even, &out_odd);

			output_stream0.write(out_even);
			output_stream1.write(out_odd);

			i++;
		}
	}
}

void x_stage2(const int stage, const int bf_gid, tapa::istreams<Data, 1>& input_stream0_0, tapa::istreams<Data, 1>& input_stream0_1, tapa::istreams<Data, 1>& input_stream1_0, tapa::istreams<Data, 1>& input_stream1_1, tapa::ostreams<Data, 2>& output_stream0, tapa::ostreams<Data, 2>& output_stream1){

	tapa::task()
		.invoke<tapa::detach>(bf_unit_x, stage, bf_gid, 1, 0, tapa::seq(), input_stream0_0, input_stream0_1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, stage, bf_gid, 1, 1, tapa::seq(), input_stream1_0, input_stream1_1, output_stream0, output_stream1)
	;
}

void x_stage4(const int stage, const int bf_gid, tapa::istreams<Data, 2>& input_stream0_0, tapa::istreams<Data, 2>& input_stream0_1, tapa::istreams<Data, 2>& input_stream1_0, tapa::istreams<Data, 2>& input_stream1_1, tapa::ostreams<Data, 4>& output_stream0, tapa::ostreams<Data, 4>& output_stream1){

	tapa::task()
		.invoke<tapa::detach, 2>(bf_unit_x, stage, bf_gid, 2, 0, tapa::seq(), input_stream0_0, input_stream0_1, output_stream0, output_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, stage, bf_gid, 2, 2, tapa::seq(), input_stream1_0, input_stream1_1, output_stream0, output_stream1)
	;
}

void x_stage8(const int stage, const int bf_gid, tapa::istreams<Data, 4>& input_stream0_0, tapa::istreams<Data, 4>& input_stream0_1, tapa::istreams<Data, 4>& input_stream1_0, tapa::istreams<Data, 4>& input_stream1_1, tapa::ostreams<Data, 8>& output_stream0, tapa::ostreams<Data, 8>& output_stream1){

	tapa::task()
		.invoke<tapa::detach, 4>(bf_unit_x, stage, bf_gid, 3, 0, tapa::seq(), input_stream0_0, input_stream0_1, output_stream0, output_stream1)
		.invoke<tapa::detach, 4>(bf_unit_x, stage, bf_gid, 3, 4, tapa::seq(), input_stream1_0, input_stream1_1, output_stream0, output_stream1)
	;
}

void x_stage16(const int stage, const int bf_gid, tapa::istreams<Data, 8>& input_stream0_0, tapa::istreams<Data, 8>& input_stream0_1, tapa::istreams<Data, 8>& input_stream1_0, tapa::istreams<Data, 8>& input_stream1_1, tapa::ostreams<Data, 16>& output_stream0, tapa::ostreams<Data, 16>& output_stream1){

	tapa::task()
		.invoke<tapa::detach, 8>(bf_unit_x, stage, bf_gid, 4, 0, tapa::seq(), input_stream0_0, input_stream0_1, output_stream0, output_stream1)
		.invoke<tapa::detach, 8>(bf_unit_x, stage, bf_gid, 4, 8, tapa::seq(), input_stream1_0, input_stream1_1, output_stream0, output_stream1)
	;
}

void x_stage32(const int stage, const int bf_gid, tapa::istreams<Data, 16>& input_stream0_0, tapa::istreams<Data, 16>& input_stream0_1, tapa::istreams<Data, 16>& input_stream1_0, tapa::istreams<Data, 16>& input_stream1_1, tapa::ostreams<Data, 32>& output_stream0, tapa::ostreams<Data, 32>& output_stream1){

	tapa::task()
		.invoke<tapa::detach, 16>(bf_unit_x, stage, bf_gid, 5, 0, tapa::seq(), input_stream0_0, input_stream0_1, output_stream0, output_stream1)
		.invoke<tapa::detach, 16>(bf_unit_x, stage, bf_gid, 5, 16, tapa::seq(), input_stream1_0, input_stream1_1, output_stream0, output_stream1)
	;
}

void x_stages( tapa::istreams<Data, BU>& input_stream0, tapa::istreams<Data, BU>& input_stream1, tapa::ostreams<Data, BU>& output_stream0, tapa::ostreams<Data, BU>& output_stream1 ){

#if num_x_stage != 1
	tapa::streams<Data, BU*(num_x_stage-1), 2> x_stream0("x_stream0");
	tapa::streams<Data, BU*(num_x_stage-1), 2> x_stream1("x_stream1");
#endif

	tapa::task()
#if num_x_stage == 1
		.invoke<tapa::detach, BU>(bf_unit_x, num_l_stage, 0, 0, 0, tapa::seq(), input_stream0, input_stream1, output_stream0, output_stream1)
#else
		.invoke<tapa::detach, BU>(bf_unit_x, num_l_stage, 0, 0, 0, tapa::seq(), input_stream0, input_stream1, x_stream0, x_stream1)
  #if num_x_stage > 5
		.invoke<tapa::detach, 16>(bf_unit_x, logN - 5, 0, 5, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 16>(bf_unit_x, logN - 5, 0, 5, 16, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		//.invoke<tapa::detach, BU/32>(x_stage32, logN - 5, tapa::seq(), x_stream0, x_stream0, x_stream1, x_stream1, x_stream0, x_stream1) 
  #endif
  #if num_x_stage > 4
		.invoke<tapa::detach, 8>(bf_unit_x, logN - 4, 0, 4, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 8>(bf_unit_x, logN - 4, 0, 4, 8, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		.invoke<tapa::detach, 8>(bf_unit_x, logN - 4, 1, 4, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 8>(bf_unit_x, logN - 4, 1, 4, 8, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		//.invoke<tapa::detach, BU/16>(x_stage16, logN - 4, tapa::seq(), x_stream0, x_stream0, x_stream1, x_stream1, x_stream0, x_stream1) 
  #endif
  #if num_x_stage > 3
		.invoke<tapa::detach, 4>(bf_unit_x, logN - 3, 0, 3, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 4>(bf_unit_x, logN - 3, 0, 3, 4, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		.invoke<tapa::detach, 4>(bf_unit_x, logN - 3, 1, 3, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 4>(bf_unit_x, logN - 3, 1, 3, 4, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		.invoke<tapa::detach, 4>(bf_unit_x, logN - 3, 2, 3, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 4>(bf_unit_x, logN - 3, 2, 3, 4, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		.invoke<tapa::detach, 4>(bf_unit_x, logN - 3, 3, 3, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 4>(bf_unit_x, logN - 3, 3, 3, 4, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		//.invoke<tapa::detach, BU/8>(x_stage8, logN - 3, tapa::seq(), x_stream0, x_stream0, x_stream1, x_stream1, x_stream0, x_stream1) 
  #endif
  #if num_x_stage > 2
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 0, 2, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 0, 2, 2, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 1, 2, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 1, 2, 2, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 2, 2, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 2, 2, 2, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 3, 2, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 3, 2, 2, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 4, 2, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 4, 2, 2, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 5, 2, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 5, 2, 2, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 6, 2, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 6, 2, 2, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 7, 2, 0, tapa::seq(), x_stream0, x_stream0, x_stream0, x_stream1)
		.invoke<tapa::detach, 2>(bf_unit_x, logN - 2, 7, 2, 2, tapa::seq(), x_stream1, x_stream1, x_stream0, x_stream1)
		//.invoke<tapa::detach, BU/4>(x_stage4, logN - 2, tapa::seq(), x_stream0, x_stream0, x_stream1, x_stream1, x_stream0, x_stream1) 
  #endif
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 0, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 0, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 1, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 1, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 2, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 2, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 3, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 3, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 4, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 4, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 5, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 5, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 6, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 6, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 7, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 7, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 8, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 8, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 9, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 9, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 10, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 10, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 11, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 11, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 12, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 12, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 13, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 13, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 14, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 14, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 15, 1, 0, tapa::seq(), x_stream0, x_stream0, output_stream0, output_stream1)
		.invoke<tapa::detach>(bf_unit_x, logN - 1, 15, 1, 1, tapa::seq(), x_stream1, x_stream1, output_stream0, output_stream1)
		//.invoke<tapa::detach, BU/2>(x_stage2, logN - 1, tapa::seq(), x_stream0, x_stream0, x_stream1, x_stream1, output_stream0, output_stream1) 
#endif
	;
}

void input_mem_stage(tapa::istream<Data>& i_stream0, tapa::istream<Data>& i_stream1, tapa::ostream<Data>& o_stream0, tapa::ostream<Data>& o_stream1){

	// memory for entry with EVEN indices
	Data mem0[2][DEPTH/2]; 
	Data mem1[2][DEPTH/2];
#pragma HLS bind_storage variable=mem0 type=RAM_S2P impl=lutram 
#pragma HLS bind_storage variable=mem1 type=RAM_S2P impl=lutram 

	// memory for entry with ODD indices
	Data mem2[2][DEPTH/2]; 
	Data mem3[2][DEPTH/2];
#pragma HLS bind_storage variable=mem2 type=RAM_S2P impl=lutram 
#pragma HLS bind_storage variable=mem3 type=RAM_S2P impl=lutram 

	//double buffer index
	ap_uint<1> rd_s = 0;
	ap_uint<1> wr_s = 1;

	//memory read/write data count
	ap_uint<logDEPTH> read_idx = 0;     
	ap_uint<logDEPTH> write_idx = 0;     

	bool read_exist = false;
	bool read_done = false;
	bool write_done = false;

INPUT_MEM_STAGE_LOOP:
	for(;;){
#pragma HLS pipeline II = 1
#pragma HLS dependence variable=mem0 type=inter false
#pragma HLS dependence variable=mem1 type=inter false
#pragma HLS dependence variable=mem2 type=inter false
#pragma HLS dependence variable=mem3 type=inter false

		if( read_exist == true && write_done == false ){
			Data data_e;
			Data data_o;

			// For even inputs 0 ~ n/2-1
			if (write_idx % 2 == 0){ // 0, 512 - 2, 514 ...
				data_e = mem0[wr_s][write_idx/2];
				data_o = mem2[wr_s][write_idx/2];
			}
			else{            // 1, 513 - 3, 515 ...
				data_e = mem1[wr_s][write_idx/2];
				data_o = mem3[wr_s][write_idx/2];
			}

			o_stream0.write(data_e);
			o_stream1.write(data_o);

			write_idx++;
			if(write_idx == 0){
				write_done = true;
			} 
		}

		if( read_done == false && !i_stream0.empty() && !i_stream1.empty() ){
			Data data_e = i_stream0.read();
			Data data_o = i_stream1.read();

			if(read_idx < DEPTH/2){
				// For even inputs 0 ~ n/2-1      
				mem0[rd_s][read_idx] = data_e;
				mem1[rd_s][read_idx] = data_o;
			}
			else{
				// For odd inputs n/2 ~ n-1
				mem2[rd_s][read_idx-DEPTH/2] = data_e;
				mem3[rd_s][read_idx-DEPTH/2] = data_o;
			}

			read_idx++;
			if(read_idx == 0){
				read_done = true;
			} 
		}

		//Go to the next polynomial when all existing data has been written out
		//and when either reading data has finished or no data has been read
		if( read_idx == 0 && (read_exist == false || write_done == true) ){
			if(read_done == true){
				read_exist = true;
			}
			else{
				read_exist = false;
			}
			read_done = false;
			write_done = false;

			wr_s = rd_s;
			rd_s ^= (ap_uint<1>)1;
		}
	}
}

#ifdef MCH

void read_dram_m(tapa::mmap<bits<DataVec>> x, tapa::ostreams<Data, 2*BU> & dramrd_streams, int poly_num){

	for(int poly = 0; poly < poly_num/CH; poly++){
        	for(int i = 0; i < n/DataCHLen; i++){
#pragma HLS PIPELINE II = 1
			DataVec data = tapa::bit_cast<DataVec>( x[poly * (n/DataCHLen) + i] ); 
			for(int d = 0; d < DataCHLen; d++){
#pragma HLS UNROLL
				dramrd_streams[(i % CORE_DRAM_WIDTH_RATIO)*DataCHLen+d].write( data[d] );			
			}
		}	
	}
}

void read_collect_2_core_m(tapa::istream<Data> & dramrd_streams0_e, tapa::istream<Data> & dramrd_streams1_e, tapa::istream<Data> & dramrd_streams0_o, tapa::istream<Data> & dramrd_streams1_o, tapa::ostream<Data> & core_istream0, tapa::ostream<Data> & core_istream1){

READ_COLLECT_LOOP:
	for(;;){		
		for(int ch = 0; ch < GROUP_CH_NUM; ch++){
			for(int i = 0; i < n/(2*BU); i++){
#pragma HLS PIPELINE II = 1
				Data data_e;
				Data data_o;
				if( ch == 0 ){
					data_e = dramrd_streams0_e.read();
					data_o = dramrd_streams0_o.read();
				}
				else{
					data_e = dramrd_streams1_e.read();
					data_o = dramrd_streams1_o.read();
				}

				core_istream0.write( data_e );
				core_istream1.write( data_o );
			}
		}
	}
}

void read_collect_4_core_m(tapa::istream<Data> & dramrd_streams0_e, tapa::istream<Data> & dramrd_streams1_e, tapa::istream<Data> & dramrd_streams2_e, tapa::istream<Data> & dramrd_streams3_e, tapa::istream<Data> & dramrd_streams0_o, tapa::istream<Data> & dramrd_streams1_o, tapa::istream<Data> & dramrd_streams2_o, tapa::istream<Data> & dramrd_streams3_o, tapa::ostream<Data> & core_istream0, tapa::ostream<Data> & core_istream1){

READ_COLLECT_LOOP:
	for(;;){		
		for(int ch = 0; ch < GROUP_CH_NUM; ch++){
			for(int i = 0; i < n/(2*BU); i++){
#pragma HLS PIPELINE II = 1
				Data data_e;
				Data data_o;
				if( ch == 0 ){
					data_e = dramrd_streams0_e.read();
					data_o = dramrd_streams0_o.read();
				}
				else if( ch == 1 ){
					data_e = dramrd_streams1_e.read();
					data_o = dramrd_streams1_o.read();
				}
				else if( ch == 2 ){
					data_e = dramrd_streams2_e.read();
					data_o = dramrd_streams2_o.read();
				}
				else{
					data_e = dramrd_streams3_e.read();
					data_o = dramrd_streams3_o.read();
				}

				core_istream0.write( data_e );
				core_istream1.write( data_o );
			}
		}
	}
}

void read_collect_8_core_m(tapa::istream<Data> & dramrd_streams0_e, tapa::istream<Data> & dramrd_streams1_e, tapa::istream<Data> & dramrd_streams2_e, tapa::istream<Data> & dramrd_streams3_e, tapa::istream<Data> & dramrd_streams4_e, tapa::istream<Data> & dramrd_streams5_e, tapa::istream<Data> & dramrd_streams6_e, tapa::istream<Data> & dramrd_streams7_e, tapa::istream<Data> & dramrd_streams0_o, tapa::istream<Data> & dramrd_streams1_o, tapa::istream<Data> & dramrd_streams2_o, tapa::istream<Data> & dramrd_streams3_o, tapa::istream<Data> & dramrd_streams4_o, tapa::istream<Data> & dramrd_streams5_o, tapa::istream<Data> & dramrd_streams6_o, tapa::istream<Data> & dramrd_streams7_o, tapa::ostream<Data> & core_istream0, tapa::ostream<Data> & core_istream1){

READ_COLLECT_LOOP:
	for(;;){		
		for(int ch = 0; ch < GROUP_CH_NUM; ch++){
			for(int i = 0; i < n/(2*BU); i++){
#pragma HLS PIPELINE II = 1
				Data data_e;
				Data data_o;
				if( ch == 0 ){
					data_e = dramrd_streams0_e.read();
					data_o = dramrd_streams0_o.read();
				}
				else if( ch == 1 ){
					data_e = dramrd_streams1_e.read();
					data_o = dramrd_streams1_o.read();
				}
				else if( ch == 2 ){
					data_e = dramrd_streams2_e.read();
					data_o = dramrd_streams2_o.read();
				}
				else if( ch == 3 ){
					data_e = dramrd_streams3_e.read();
					data_o = dramrd_streams3_o.read();
				}
				else if( ch == 4 ){
					data_e = dramrd_streams4_e.read();
					data_o = dramrd_streams4_o.read();
				}
				else if( ch == 5 ){
					data_e = dramrd_streams5_e.read();
					data_o = dramrd_streams5_o.read();
				}
				else if( ch == 6 ){
					data_e = dramrd_streams6_e.read();
					data_o = dramrd_streams6_o.read();
				}
				else{
					data_e = dramrd_streams7_e.read();
					data_o = dramrd_streams7_o.read();
				}

				core_istream0.write( data_e );
				core_istream1.write( data_o );
			}
		}
	}
}

void read_collect_2_m(tapa::istreams<Data, BU> & dramrd_streams0_e, tapa::istreams<Data, BU> & dramrd_streams0_o, tapa::istreams<Data, BU> & dramrd_streams1_e, tapa::istreams<Data, BU> & dramrd_streams1_o, tapa::ostreams<Data, BU> & core_istreams0, tapa::ostreams<Data, BU> & core_istreams1 ){

	tapa::task()
		.invoke<tapa::detach, BU>(read_collect_2_core_m, dramrd_streams0_e, dramrd_streams1_e, dramrd_streams0_o, dramrd_streams1_o, core_istreams0, core_istreams1)
	;
}

void read_collect_4_m(tapa::istreams<Data, BU> & dramrd_streams0_e, tapa::istreams<Data, BU> & dramrd_streams0_o, tapa::istreams<Data, BU> & dramrd_streams1_e, tapa::istreams<Data, BU> & dramrd_streams1_o, tapa::istreams<Data, BU> & dramrd_streams2_e, tapa::istreams<Data, BU> & dramrd_streams2_o, tapa::istreams<Data, BU> & dramrd_streams3_e, tapa::istreams<Data, BU> & dramrd_streams3_o, tapa::ostreams<Data, BU> & core_istreams0, tapa::ostreams<Data, BU> & core_istreams1 ){

	tapa::task()
		.invoke<tapa::detach, BU>(read_collect_4_core_m, dramrd_streams0_e, dramrd_streams1_e, dramrd_streams2_e, dramrd_streams3_e, dramrd_streams0_o, dramrd_streams1_o, dramrd_streams2_o, dramrd_streams3_o, core_istreams0, core_istreams1)
	;
}

void read_collect_8_m(tapa::istreams<Data, BU> & dramrd_streams0_e, tapa::istreams<Data, BU> & dramrd_streams0_o, tapa::istreams<Data, BU> & dramrd_streams1_e, tapa::istreams<Data, BU> & dramrd_streams1_o, tapa::istreams<Data, BU> & dramrd_streams2_e, tapa::istreams<Data, BU> & dramrd_streams2_o, tapa::istreams<Data, BU> & dramrd_streams3_e, tapa::istreams<Data, BU> & dramrd_streams3_o, tapa::istreams<Data, BU> & dramrd_streams4_e, tapa::istreams<Data, BU> & dramrd_streams4_o, tapa::istreams<Data, BU> & dramrd_streams5_e, tapa::istreams<Data, BU> & dramrd_streams5_o, tapa::istreams<Data, BU> & dramrd_streams6_e, tapa::istreams<Data, BU> & dramrd_streams6_o, tapa::istreams<Data, BU> & dramrd_streams7_e, tapa::istreams<Data, BU> & dramrd_streams7_o, tapa::ostreams<Data, BU> & core_istreams0, tapa::ostreams<Data, BU> & core_istreams1 ){

	tapa::task()
		.invoke<tapa::detach, BU>(read_collect_8_core_m, dramrd_streams0_e, dramrd_streams1_e, dramrd_streams2_e, dramrd_streams3_e, dramrd_streams4_e, dramrd_streams5_e, dramrd_streams6_e, dramrd_streams7_e, dramrd_streams0_o, dramrd_streams1_o, dramrd_streams2_o, dramrd_streams3_o, dramrd_streams4_o, dramrd_streams5_o, dramrd_streams6_o, dramrd_streams7_o, core_istreams0, core_istreams1)
	;
}

void read_collect_m(tapa::istreams<Data, 2*BU*GROUP_CH_NUM> & dramrd_streams, tapa::ostreams<Data, BU> & core_istreams0, tapa::ostreams<Data, BU> & core_istreams1 ){

	tapa::task()
#if GROUP_CH_NUM == 2
		.invoke<tapa::detach, 1>(read_collect_2_m, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, core_istreams0, core_istreams1)
#elif GROUP_CH_NUM == 4
		.invoke<tapa::detach, 1>(read_collect_4_m, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, core_istreams0, core_istreams1)
#elif GROUP_CH_NUM == 8
		.invoke<tapa::detach, 1>(read_collect_8_m, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, dramrd_streams, core_istreams0, core_istreams1)
#endif
	;
}

void write_dist_2_core_m(tapa::ostreams<Data,2> & dramwr_streams0, tapa::ostreams<Data,2> & dramwr_streams1, tapa::istream<Data> & core_ostream0, tapa::istream<Data> & core_ostream1){

WRITE_DIST_LOOP:
	for(;;){		
		for(int ch = 0; ch < GROUP_CH_NUM; ch++){
			for(int i = 0; i < n/(2*BU); i++){
#pragma HLS PIPELINE II = 1
				Data data_e = core_ostream0.read();
				Data data_o = core_ostream1.read();

				if( ch == 0 ){ 
					dramwr_streams0[0].write( data_e );
					dramwr_streams0[1].write( data_o );
				}
				else{ 
					dramwr_streams1[0].write( data_e );
					dramwr_streams1[1].write( data_o );
				}
			}
		}
	}
}

void write_dist_4_core_m(tapa::ostreams<Data,2> & dramwr_streams0, tapa::ostreams<Data,2> & dramwr_streams1, tapa::ostreams<Data,2> & dramwr_streams2, tapa::ostreams<Data,2> & dramwr_streams3, tapa::istream<Data> & core_ostream0, tapa::istream<Data> & core_ostream1){

WRITE_DIST_LOOP:
	for(;;){		
		for(int ch = 0; ch < GROUP_CH_NUM; ch++){
			for(int i = 0; i < n/(2*BU); i++){
#pragma HLS PIPELINE II = 1
				Data data_e = core_ostream0.read();
				Data data_o = core_ostream1.read();

				if( ch == 0 ){ 
					dramwr_streams0[0].write( data_e );
					dramwr_streams0[1].write( data_o );
				}
				else if( ch == 1 ){ 
					dramwr_streams1[0].write( data_e );
					dramwr_streams1[1].write( data_o );
				}
				else if( ch == 2 ){ 
					dramwr_streams2[0].write( data_e );
					dramwr_streams2[1].write( data_o );
				}
				else{ 
					dramwr_streams3[0].write( data_e );
					dramwr_streams3[1].write( data_o );
				}
			}
		}
	}
}

void write_dist_8_core_m(tapa::ostreams<Data,2> & dramwr_streams0, tapa::ostreams<Data,2> & dramwr_streams1, tapa::ostreams<Data,2> & dramwr_streams2, tapa::ostreams<Data,2> & dramwr_streams3, tapa::ostreams<Data,2> & dramwr_streams4, tapa::ostreams<Data,2> & dramwr_streams5, tapa::ostreams<Data,2> & dramwr_streams6, tapa::ostreams<Data,2> & dramwr_streams7, tapa::istream<Data> & core_ostream0, tapa::istream<Data> & core_ostream1){

WRITE_DIST_LOOP:
	for(;;){		
		for(int ch = 0; ch < GROUP_CH_NUM; ch++){
			for(int i = 0; i < n/(2*BU); i++){
#pragma HLS PIPELINE II = 1
				Data data_e = core_ostream0.read();
				Data data_o = core_ostream1.read();

				if( ch == 0 ){ 
					dramwr_streams0[0].write( data_e );
					dramwr_streams0[1].write( data_o );
				}
				else if( ch == 1 ){ 
					dramwr_streams1[0].write( data_e );
					dramwr_streams1[1].write( data_o );
				}
				else if( ch == 2 ){ 
					dramwr_streams2[0].write( data_e );
					dramwr_streams2[1].write( data_o );
				}
				else if( ch == 3 ){ 
					dramwr_streams3[0].write( data_e );
					dramwr_streams3[1].write( data_o );
				}
				else if( ch == 4 ){ 
					dramwr_streams4[0].write( data_e );
					dramwr_streams4[1].write( data_o );
				}
				else if( ch == 5 ){ 
					dramwr_streams5[0].write( data_e );
					dramwr_streams5[1].write( data_o );
				}
				else if( ch == 6 ){ 
					dramwr_streams6[0].write( data_e );
					dramwr_streams6[1].write( data_o );
				}
				else{ 
					dramwr_streams7[0].write( data_e );
					dramwr_streams7[1].write( data_o );
				}
			}
		}
	}
}

void write_dist_2_m(tapa::ostreams<Data, 2*BU> & dramwr_streams0, tapa::ostreams<Data, 2*BU> & dramwr_streams1, tapa::istreams<Data, BU> & core_ostreams0, tapa::istreams<Data, BU> & core_ostreams1 ){

	tapa::task()
		.invoke<tapa::detach, BU>(write_dist_2_core_m, dramwr_streams0, dramwr_streams1, core_ostreams0, core_ostreams1)
	;
}

void write_dist_4_m(tapa::ostreams<Data, 2*BU> & dramwr_streams0, tapa::ostreams<Data, 2*BU> & dramwr_streams1, tapa::ostreams<Data, 2*BU> & dramwr_streams2, tapa::ostreams<Data, 2*BU> & dramwr_streams3, tapa::istreams<Data, BU> & core_ostreams0, tapa::istreams<Data, BU> & core_ostreams1 ){

	tapa::task()
		.invoke<tapa::detach, BU>(write_dist_4_core_m, dramwr_streams0, dramwr_streams1, dramwr_streams2, dramwr_streams3, core_ostreams0, core_ostreams1)
	;
}

void write_dist_8_m(tapa::ostreams<Data, 2*BU> & dramwr_streams0, tapa::ostreams<Data, 2*BU> & dramwr_streams1, tapa::ostreams<Data, 2*BU> & dramwr_streams2, tapa::ostreams<Data, 2*BU> & dramwr_streams3, tapa::ostreams<Data, 2*BU> & dramwr_streams4, tapa::ostreams<Data, 2*BU> & dramwr_streams5, tapa::ostreams<Data, 2*BU> & dramwr_streams6, tapa::ostreams<Data, 2*BU> & dramwr_streams7, tapa::istreams<Data, BU> & core_ostreams0, tapa::istreams<Data, BU> & core_ostreams1 ){

	tapa::task()
		.invoke<tapa::detach, BU>(write_dist_8_core_m, dramwr_streams0, dramwr_streams1, dramwr_streams2, dramwr_streams3, dramwr_streams4, dramwr_streams5, dramwr_streams6, dramwr_streams7, core_ostreams0, core_ostreams1)
	;
}

void write_dist_m(tapa::ostreams<Data, 2*BU*GROUP_CH_NUM> & dramwr_streams, tapa::istreams<Data, BU> & core_ostreams0, tapa::istreams<Data, BU> & core_ostreams1 ){

	tapa::task()
#if GROUP_CH_NUM == 2
		.invoke<tapa::detach, 1>(write_dist_2_m, dramwr_streams, dramwr_streams, core_ostreams0, core_ostreams1)
#elif GROUP_CH_NUM == 4
		.invoke<tapa::detach, 1>(write_dist_4_m, dramwr_streams, dramwr_streams, dramwr_streams, dramwr_streams, core_ostreams0, core_ostreams1)
#elif GROUP_CH_NUM == 8
		.invoke<tapa::detach, 1>(write_dist_8_m, dramwr_streams, dramwr_streams, dramwr_streams, dramwr_streams, dramwr_streams, dramwr_streams, dramwr_streams, dramwr_streams, core_ostreams0, core_ostreams1)
#endif
	;
}

void write_dram_m(tapa::mmap<bits<DataVec>> y, tapa::istreams<Data, 2*BU> & dramwr_streams, int poly_num){

	for(int poly = 0; poly < poly_num/CH; poly++){
        	for(int i = 0; i < n/DataCHLen; i++){
#pragma HLS PIPELINE II = 1
			DataVec data;
			for(int d = 0; d < DataCHLen; d++){
#pragma HLS UNROLL
				data[d] = dramwr_streams[(i % CORE_DRAM_WIDTH_RATIO)*DataCHLen+d].read();			
			}
            		y[poly * (n/DataCHLen) + i] =  tapa::bit_cast<bits<DataVec>>(data);
		}	
	}
}

#else //MCH

void read_dram_s(tapa::mmap<bits<DataVec>> x, tapa::ostreams<DataVec, GROUP_CORE_NUM> & dramrd_streams, int poly_num){

	for(int poly = 0; poly < poly_num/CH; poly++){
	       	for(int i = 0; i < n/DataCHLen; i++){
#pragma HLS PIPELINE II = 1
			DataVec data = tapa::bit_cast<DataVec>( x[poly * (n/DataCHLen) + i] );
			dramrd_streams[poly%GROUP_CORE_NUM].write(data);
		}
	}
}

void read_dist_s(tapa::istream<DataVec> & dramrd_stream, tapa::ostreams<Data, BU> & core_istreams0, tapa::ostreams<Data, BU> & core_istreams1){

READ_DIST_S_LOOP:
	for(;;){
#pragma HLS PIPELINE II = DRAM_CORE_WIDTH_RATIO
		if( !dramrd_stream.empty() ){
			DataVec datavec = dramrd_stream.read();
			for(int core = 0; core < DRAM_CORE_WIDTH_RATIO; core++){
				for(int d = 0; d < BU; d++){
#pragma HLS UNROLL	
					core_istreams0[d].write( static_cast<Data>(datavec[core*2*BU+d]) );
					core_istreams1[d].write( static_cast<Data>(datavec[core*2*BU+BU+d]) );
				}
			}
		}
	}
}

void write_reshape_s(tapa::ostream<DataVec> & dramwr_stream, tapa::istreams<Data, BU> & core_ostreams0, tapa::istreams<Data, BU> & core_ostreams1 ){

WRITE_RESHAPE_S_LOOP:
	for(;;){
#pragma HLS PIPELINE II = DRAM_CORE_WIDTH_RATIO
		DataVec datavec;
		for(int c = 0; c < DRAM_CORE_WIDTH_RATIO; c++){
			for(int d = 0; d < BU; d++){
				Data data_e = core_ostreams0[d].read();
				Data data_o = core_ostreams1[d].read();
				datavec[c*2*BU+2*d] = static_cast<HostData>(data_e);
				datavec[c*2*BU+2*d+1] = static_cast<HostData>(data_o);
			}
		}
		dramwr_stream.write(datavec);
	}
}

void write_dram_s(tapa::mmap<bits<DataVec>> y, tapa::istreams<DataVec, GROUP_CORE_NUM> & dramwr_streams, int poly_num){

	for(int poly = 0; poly < poly_num/CH; poly++){
	       	for(int i = 0; i < n/DataCHLen; i++){
#pragma HLS PIPELINE II = 1
			DataVec data = dramwr_streams[poly%GROUP_CORE_NUM].read();
            		y[poly * (n/DataCHLen) + i] =  tapa::bit_cast<bits<DataVec>>(data);
		}
	}
}

#endif //MCH


void ntt_core(tapa::istreams<Data, BU> core_istreams0, tapa::istreams<Data, BU> core_istreams1, tapa::ostreams<Data, BU> core_ostreams0, tapa::ostreams<Data, BU> core_ostreams1){

	tapa::streams<Data, BU*(num_l_stage+1), 2> core_streams0("core_streams");
	tapa::streams<Data, BU*(num_l_stage+1), 2> core_streams1("core_streams");
	//tapa::streams<Data, BU*(logN), 2> core_streams0("core_streams");
	//tapa::streams<Data, BU*(logN), 2> core_streams1("core_streams");


	tapa::task()
		.invoke<tapa::detach, BU>(input_mem_stage, core_istreams0, core_istreams1, core_streams0, core_streams1)
		.invoke<tapa::detach, num_l_stage>(l_stages, tapa::seq(), core_streams0, core_streams1, core_streams0, core_streams1)
		.invoke<tapa::detach>(x_stages, core_streams0, core_streams1, core_ostreams0, core_ostreams1); 
}

#ifndef MCH

void ntt_group_dram1(tapa::mmap<bits<DataVec>> x, tapa::mmap<bits<DataVec>> y, int poly_num){

	tapa::streams<DataVec, GROUP_CORE_NUM, POLY_FIFO_DEPTH_S> dramrd_streams("dramrd_streams");
	tapa::streams<DataVec, GROUP_CORE_NUM, POLY_FIFO_DEPTH_S> dramwr_streams("dramwr_streams");
	tapa::streams<Data, BU*GROUP_CORE_NUM, 2> core_istreams0("core_istreams0");
	tapa::streams<Data, BU*GROUP_CORE_NUM, 2> core_istreams1("core_istreams1");
	tapa::streams<Data, BU*GROUP_CORE_NUM, 2> core_ostreams0("core_ostreams0");
	tapa::streams<Data, BU*GROUP_CORE_NUM, 2> core_ostreams1("core_ostreams1");

	tapa::task()
		.invoke<tapa::join>(read_dram_s, x, dramrd_streams, poly_num)
	 	.invoke<tapa::detach, GROUP_CORE_NUM>(read_dist_s, dramrd_streams, core_istreams0, core_istreams1)

		.invoke<tapa::detach, GROUP_CORE_NUM>(ntt_core, core_istreams0, core_istreams1, core_ostreams0, core_ostreams1)

		.invoke<tapa::detach, GROUP_CORE_NUM>(write_reshape_s, dramwr_streams, core_ostreams0, core_ostreams1)
		.invoke<tapa::join>(write_dram_s, y, dramwr_streams, poly_num)
	;
}

#else //MCH

void ntt_group_dram2(
	tapa::mmap<bits<DataVec>> x0, 
	tapa::mmap<bits<DataVec>> x1, 
	tapa::mmap<bits<DataVec>> y0, 
	tapa::mmap<bits<DataVec>> y1, 
	int poly_num){

	tapa::streams<Data, 2*BU*GROUP_CH_NUM, POLY_FIFO_DEPTH_M> dramrd_streams("dramrd_streams");
	tapa::streams<Data, 2*BU*GROUP_CH_NUM, POLY_FIFO_DEPTH_M> dramwr_streams("dramwr_streams");
	tapa::streams<Data, BU, 2> core_istreams0("core_istreams0");
	tapa::streams<Data, BU, 2> core_istreams1("core_istreams1");
	tapa::streams<Data, BU, 2> core_ostreams0("core_ostreams0");
	tapa::streams<Data, BU, 2> core_ostreams1("core_ostreams1");

	tapa::task()
		.invoke<tapa::join>(read_dram_m, x0, dramrd_streams, poly_num)
		.invoke<tapa::join>(read_dram_m, x1, dramrd_streams, poly_num)
		.invoke<tapa::detach>(read_collect_m, dramrd_streams, core_istreams0, core_istreams1)

		.invoke<tapa::detach>(ntt_core, core_istreams0, core_istreams1, core_ostreams0, core_ostreams1)

		.invoke<tapa::detach>(write_dist_m, dramwr_streams, core_ostreams0, core_ostreams1)
		.invoke<tapa::join>(write_dram_m, y0, dramwr_streams, poly_num)
		.invoke<tapa::join>(write_dram_m, y1, dramwr_streams, poly_num)
	;
}

void ntt_group_dram4(
	tapa::mmap<bits<DataVec>> x0, 
	tapa::mmap<bits<DataVec>> x1, 
	tapa::mmap<bits<DataVec>> x2, 
	tapa::mmap<bits<DataVec>> x3, 
	tapa::mmap<bits<DataVec>> y0, 
	tapa::mmap<bits<DataVec>> y1, 
	tapa::mmap<bits<DataVec>> y2, 
	tapa::mmap<bits<DataVec>> y3, 
	int poly_num){

	tapa::streams<Data, 2*BU*GROUP_CH_NUM, POLY_FIFO_DEPTH_M> dramrd_streams("dramrd_streams");
	tapa::streams<Data, 2*BU*GROUP_CH_NUM, POLY_FIFO_DEPTH_M> dramwr_streams("dramwr_streams");
	tapa::streams<Data, BU, 2> core_istreams0("core_istreams0");
	tapa::streams<Data, BU, 2> core_istreams1("core_istreams1");
	tapa::streams<Data, BU, 2> core_ostreams0("core_ostreams0");
	tapa::streams<Data, BU, 2> core_ostreams1("core_ostreams1");

	tapa::task()
		.invoke<tapa::join>(read_dram_m, x0, dramrd_streams, poly_num)
		.invoke<tapa::join>(read_dram_m, x1, dramrd_streams, poly_num)
		.invoke<tapa::join>(read_dram_m, x2, dramrd_streams, poly_num)
		.invoke<tapa::join>(read_dram_m, x3, dramrd_streams, poly_num)
		.invoke<tapa::detach>(read_collect_m, dramrd_streams, core_istreams0, core_istreams1)

		.invoke<tapa::detach>(ntt_core, core_istreams0, core_istreams1, core_ostreams0, core_ostreams1)

		.invoke<tapa::detach>(write_dist_m, dramwr_streams, core_ostreams0, core_ostreams1)
		.invoke<tapa::join>(write_dram_m, y0, dramwr_streams, poly_num)
		.invoke<tapa::join>(write_dram_m, y1, dramwr_streams, poly_num)
		.invoke<tapa::join>(write_dram_m, y2, dramwr_streams, poly_num)
		.invoke<tapa::join>(write_dram_m, y3, dramwr_streams, poly_num)
	;
}

void ntt_group_dram8(
	tapa::mmap<bits<DataVec>> x0, 
	tapa::mmap<bits<DataVec>> x1, 
	tapa::mmap<bits<DataVec>> x2, 
	tapa::mmap<bits<DataVec>> x3, 
	tapa::mmap<bits<DataVec>> x4, 
	tapa::mmap<bits<DataVec>> x5, 
	tapa::mmap<bits<DataVec>> x6, 
	tapa::mmap<bits<DataVec>> x7, 
	tapa::mmap<bits<DataVec>> y0, 
	tapa::mmap<bits<DataVec>> y1, 
	tapa::mmap<bits<DataVec>> y2, 
	tapa::mmap<bits<DataVec>> y3, 
	tapa::mmap<bits<DataVec>> y4, 
	tapa::mmap<bits<DataVec>> y5, 
	tapa::mmap<bits<DataVec>> y6, 
	tapa::mmap<bits<DataVec>> y7, 
	int poly_num){

	tapa::streams<Data, 2*BU*GROUP_CH_NUM, POLY_FIFO_DEPTH_M> dramrd_streams("dramrd_streams");
	tapa::streams<Data, 2*BU*GROUP_CH_NUM, POLY_FIFO_DEPTH_M> dramwr_streams("dramwr_streams");
	tapa::streams<Data, BU, 2> core_istreams0("core_istreams0");
	tapa::streams<Data, BU, 2> core_istreams1("core_istreams1");
	tapa::streams<Data, BU, 2> core_ostreams0("core_ostreams0");
	tapa::streams<Data, BU, 2> core_ostreams1("core_ostreams1");

	tapa::task()
		.invoke<tapa::join>(read_dram_m, x0, dramrd_streams, poly_num)
		.invoke<tapa::join>(read_dram_m, x1, dramrd_streams, poly_num)
		.invoke<tapa::join>(read_dram_m, x2, dramrd_streams, poly_num)
		.invoke<tapa::join>(read_dram_m, x3, dramrd_streams, poly_num)
		.invoke<tapa::join>(read_dram_m, x4, dramrd_streams, poly_num)
		.invoke<tapa::join>(read_dram_m, x5, dramrd_streams, poly_num)
		.invoke<tapa::join>(read_dram_m, x6, dramrd_streams, poly_num)
		.invoke<tapa::join>(read_dram_m, x7, dramrd_streams, poly_num)
		.invoke<tapa::detach>(read_collect_m, dramrd_streams, core_istreams0, core_istreams1)

		.invoke<tapa::detach>(ntt_core, core_istreams0, core_istreams1, core_ostreams0, core_ostreams1)

		.invoke<tapa::detach>(write_dist_m, dramwr_streams, core_ostreams0, core_ostreams1)
		.invoke<tapa::join>(write_dram_m, y0, dramwr_streams, poly_num)
		.invoke<tapa::join>(write_dram_m, y1, dramwr_streams, poly_num)
		.invoke<tapa::join>(write_dram_m, y2, dramwr_streams, poly_num)
		.invoke<tapa::join>(write_dram_m, y3, dramwr_streams, poly_num)
		.invoke<tapa::join>(write_dram_m, y4, dramwr_streams, poly_num)
		.invoke<tapa::join>(write_dram_m, y5, dramwr_streams, poly_num)
		.invoke<tapa::join>(write_dram_m, y6, dramwr_streams, poly_num)
		.invoke<tapa::join>(write_dram_m, y7, dramwr_streams, poly_num)
	;
}

#endif //MCH

void ntt(tapa::mmaps<bits<DataVec>, 2*CH> hbm_ch, int poly_num){

	tapa::task()
#if GROUP_CH_NUM == 1
		.invoke<tapa::join, GROUP_NUM>(ntt_group_dram1, hbm_ch, hbm_ch, poly_num )
#elif GROUP_CH_NUM == 2
		.invoke<tapa::join, GROUP_NUM>(ntt_group_dram2, hbm_ch, hbm_ch, hbm_ch, hbm_ch, poly_num )
#elif GROUP_CH_NUM == 4
		.invoke<tapa::join, GROUP_NUM>(ntt_group_dram4, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, poly_num )
#elif GROUP_CH_NUM == 8
		.invoke<tapa::join, GROUP_NUM>(ntt_group_dram8, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, hbm_ch, poly_num )
#else
    #error "GROUP_CH_NUM must be one of 1, 2, 4, or 8"
#endif
	;
}

/*
void ntt(tapa::mmaps<bits<DataVec>, CH> x, tapa::mmaps<bits<DataVec>, CH> y, int poly_num){

#ifdef MCH
	tapa::streams<Data, 2*BU*CH, POLY_FIFO_DEPTH_M> dramrd_streams("dramrd_streams");
	tapa::streams<Data, 2*BU*CH, POLY_FIFO_DEPTH_M> dramwr_streams("dramwr_streams");
#else
	tapa::streams<DataVec, NUM_CORE, POLY_FIFO_DEPTH_S> dramrd_streams("dramrd_streams");
	tapa::streams<DataVec, NUM_CORE, POLY_FIFO_DEPTH_S> dramwr_streams("dramwr_streams");
#endif
	tapa::streams<Data, BU*NUM_CORE, 2> core_istreams_e("core_istreams_e");
	tapa::streams<Data, BU*NUM_CORE, 2> core_istreams_o("core_istreams_o");

	tapa::streams<Data, BU*NUM_CORE, 2> core_ostreams_e("core_ostreams_e");
	tapa::streams<Data, BU*NUM_CORE, 2> core_ostreams_o("core_ostreams_o");

	tapa::task()
#ifdef MCH
		.invoke<tapa::join, CH>(read_dram_m, x, dramrd_streams, poly_num)
		.invoke<tapa::detach, GROUP_NUM>(read_collect_m, dramrd_streams, core_istreams_e, core_istreams_o)
#else
		.invoke<tapa::join, CH>(read_dram_s, x, dramrd_streams, poly_num)
	 	.invoke<tapa::detach, NUM_CORE>(read_dist_s, dramrd_streams, core_istreams_e, core_istreams_o)
#endif

		.invoke<tapa::detach, NUM_CORE>(ntt_core, core_istreams_e, core_istreams_o, core_ostreams_e, core_ostreams_o)

#ifdef MCH
		.invoke<tapa::detach, GROUP_NUM>(write_dist_m, dramwr_streams, core_ostreams_e, core_ostreams_o)
		.invoke<tapa::join, CH>(write_dram_m, y, dramwr_streams, poly_num)
#else
		.invoke<tapa::detach, NUM_CORE>(write_reshape_s, dramwr_streams, core_ostreams_e, core_ostreams_o)
		.invoke<tapa::join, CH>(write_dram_s, y, dramwr_streams, poly_num)
#endif
	;

}
*/
