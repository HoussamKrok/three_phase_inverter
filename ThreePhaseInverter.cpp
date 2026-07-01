/*
 *
 * Copyright (c) 2021-2024 LAAS-CNRS
 *
 *   This program is free software: you can redistribute it and/or modify
 *   it under the terms of the GNU Lesser General Public License as published by
 *   the Free Software Foundation, either version 2.1 of the License, or
 *   (at your option) any later version.
 *
 *   This program is distributed in the hope that it will be useful,
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *   GNU Lesser General Public License for more details.
 *
 *   You should have received a copy of the GNU Lesser General Public License
 *   along with this program.  If not, see <https://www.gnu.org/licenses/>.
 *
 * SPDX-License-Identifier: LGPL-2.1
 */

/**
 * @brief  This file is a power control class for three phase inverters
 *
 * @author Regis Ruelland <rruelland@laas.fr>
 * @author Luiz Villa <luiz.villa@laas.fr>
 */


#include "ThreePhaseInverter.h"
#include "pid.h"

// Constructor for ThreePhaseInverter
ThreePhaseInverter::ThreePhaseInverter() : _w(0.0F) {}

// Initialization function for ThreePhaseInverter
int8_t ThreePhaseInverter::init(inverter_mode mode, float32_t V_bus, float32_t grid_Vpk, float32_t grid_w0, float32_t Ts) {

    // parameters of the PLL
    float32_t rise_time = 1.0F * 2.0F * PI / grid_w0;
    float32_t wn = 3.0F / rise_time;
    float32_t xsi = 0.7F;
    float32_t Kp = 2 * wn * xsi / grid_Vpk;
    float32_t Ki = (wn * wn) / grid_Vpk;

    _mode = mode;

    _grid_Vpk = grid_Vpk;
    _w = grid_w0;
    _w_ref = grid_w0;
    _Ts = Ts;
    _theta = 0;
    _next_theta = 0;
    _V_bus = V_bus;

    _pll_pi_params.Ts = Ts;
    _pll_pi_params.Td = 0.0;
    _pll_pi_params.N = 1;
    _pll_pi_params.Ti = Kp / Ki;
    _pll_pi_params.Kp = Kp;
    _pll_pi_params.lower_bound = -10.0F * _w_ref;
    _pll_pi_params.upper_bound = 10.0F * _w_ref;

    _pll_pi.init(_pll_pi_params);
    _pll_pi.reset(grid_w0);

    _Idq_ref.d = 0.0;
    _Idq_ref.q = 0.0;
    _Vdq_ref.d = 0.0;
    _Vdq_ref.q = 0.0;

    _Idq_ref_max.d = 8.0;
    _Idq_ref_max.q = 1.0;
    _Idq_ref_min.d = -0.1;
    _Idq_ref_min.q = -0.1;

    _Vdq_ref_max.d = 30.0;
    _Vdq_ref_max.q = 30.0;
    _Vdq_ref_min.d = -0.1;
    _Vdq_ref_min.q = -0.1;

    _Idq_ref_delta.d = 0.0;
    _Idq_ref_delta.q = 0.0;

    if(_mode == FORMING){
        _current_pi_params.Ts = _Ts;      
        _current_pi_params.Kp = 0.001;      // kp is 2* 66e-6 Henry/100e-3 seconds
        _current_pi_params.Ti = 0.001/3000;      // Ti is 4*Taui = 400e-3
        _current_pi_params.Td = 0.0;
        _current_pi_params.N = 1.0;
        _current_pi_params.upper_bound = 30;
        _current_pi_params.lower_bound = -30;
    }else{
        _current_pi_params.Ts = _Ts;      
        _current_pi_params.Kp = 0.001;      // kp is 2* 66e-6 Henry/100e-3 seconds
        _current_pi_params.Ti = 0.0003;      // Ti is 4*Taui = 400e-3
        _current_pi_params.Td = 0.0;
        _current_pi_params.N = 1.0;
        _current_pi_params.upper_bound = 30;
        _current_pi_params.lower_bound = -30;
    }
    _current_d_pi.init(_current_pi_params);
    _current_q_pi.init(_current_pi_params);
    _current_d_pi.reset();
    _current_q_pi.reset();


    _voltage_pi_params.Ts = _Ts;      
    _voltage_pi_params.Kp = 0.01;      // kp is 2* 66e-6 Henry/100e-3 seconds
    _voltage_pi_params.Ti = 0.003;      // Ti is 4*Taui = 400e-3
    _voltage_pi_params.Td = 0.0;
    _voltage_pi_params.N = 1.0;
    _voltage_pi_params.upper_bound = 30;
    _voltage_pi_params.lower_bound = -30;

    _voltage_d_pi.init(_voltage_pi_params);
    _voltage_q_pi.init(_voltage_pi_params);
    _voltage_d_pi.reset();
    _voltage_q_pi.reset();

    _power_on = false;

    _sync = false;
    _sync_delay_counter = 0; 
    _sync_min_delay = 1000;



    return 0;  // Return 0 to indicate success
}


// Calculate function for ThreePhaseInverter
three_phase_t ThreePhaseInverter::calculateDuty(three_phase_t _Vabc, three_phase_t _Iabc) {


    if(_mode == FORMING){
        _w = _w_ref;
    }else if(_mode == FOLLOWING){
        _w = _w_ref + _pll_pi.calculateWithReturn(0, -1.0*_Vdq.q);
        _Idq_ref = Transform::to_dqo(_Iabc_ref,_theta);
    }

    _theta = ot_modulo_2pi(_theta + _w * _Ts);  

    _Vdq = Transform::to_dqo(_Vabc, _theta);
    _Idq = Transform::to_dqo(_Iabc, _theta);

    if(_mode == FORMING){

        _Idq_ref_delta.d = _voltage_d_pi.calculateWithReturn(_Vdq_ref.d, _Vdq.d); 
        _Idq_ref_delta.q = _voltage_q_pi.calculateWithReturn(_Vdq_ref.q, _Vdq.q); 

        _Vdq_output.d = _current_d_pi.calculateWithReturn(_Idq_ref.d + _Idq_ref_delta.d, _Idq.d); 
        _Vdq_output.q = _current_q_pi.calculateWithReturn(_Idq_ref.q + _Idq_ref_delta.q, _Idq.q); 

        _Vdq_output.d = _Vdq_output.d + _Vdq_ref.d; 
        _Vdq_output.q = _Vdq_output.q + _Vdq_ref.q;

    }else if(_mode == FOLLOWING && _sync == true){

        if(_power_on == false){     //this if statement happens in startup Mode
            _Vdq_output.d = 0.0; 
            _Vdq_output.q = 0.0;
            _current_d_pi.reset(); 
            _current_q_pi.reset();
        } else if(_power_on == true){   //this "if" statement happens in Power Mode
            _Vdq_output.d = _current_d_pi.calculateWithReturn(_Idq_ref.d, _Idq.d); 
            _Vdq_output.q = _current_q_pi.calculateWithReturn(_Idq_ref.q, _Idq.q); 
        }
        _Vdq_output.d = _Vdq_output.d + _Vdq.d; 
        _Vdq_output.q = _Vdq_output.q + _Vdq.q;

    }else if(_mode == FOLLOWING && _sync == false){     // this "if" is the one that makes our PLL synched in terms of voltage (our voltage constraint 
                                                        // follows the desired voltage curve, which means that the PLL is synched, because we need Vq to go to Vqref = 0V)
                                                        // Vq goes to Vqref in line 140.

        if (_Vdq.q < _sync_power_tolerance &&       
			_Vdq.q > -_sync_power_tolerance && 
            _sync_delay_counter > _sync_min_delay)
		{
			_sync = true;
            _sync_delay_counter = 0;
		}
        _sync_delay_counter++;
    }


    _Vabc_output = Transform::to_threephase(_Vdq_output, _theta);

    _Vond.a = _Vabc_output.a;
    _Vond.b = _Vabc_output.b;
    _Vond.c = _Vabc_output.c;

    _duty_cycle.a = _Vond.a /(/*2.0F **/ _V_bus ) + 0.5F;       
    _duty_cycle.b = _Vond.b /(/*2.0F **/ _V_bus ) + 0.5F;
    _duty_cycle.c = _Vond.c /(/*2.0F **/ _V_bus ) + 0.5F;

    // // Calculate active and reactive power
    _power.d = 0.5F * (_Vdq.d * _Idq.d + _Vdq.q * _Idq.q);
    _power.q = 0.5F * (_Idq.d * _Vdq.q - _Idq.q * _Vdq.d);

    return _duty_cycle;

}

dqo_t ThreePhaseInverter::getVdq(){
    return _Vdq;
}

dqo_t ThreePhaseInverter::getVdqOut(){
    return _Vdq_output;
}


dqo_t ThreePhaseInverter::getIdq(){
    return _Idq;
}

dqo_t ThreePhaseInverter::getIdqRef(){
    return _Idq_ref;
}

dqo_t ThreePhaseInverter::getIdqRefDelta(){
    return _Idq_ref_delta;
}

dqo_t ThreePhaseInverter::getPower(){
    return _power;
}

three_phase_t ThreePhaseInverter::getIabc(){
    return _Iabc;
}

three_phase_t ThreePhaseInverter::getVabc(){
    return _Vabc;
}

three_phase_t ThreePhaseInverter::getVabcOutput(){
    return _Vabc_output;
}


float32_t ThreePhaseInverter::getTheta(){
    return _theta;
}


float32_t ThreePhaseInverter::getw(){
    return _w;
}

bool ThreePhaseInverter::getSync(){
    return _sync;
}


void ThreePhaseInverter::setVBus(float32_t V_bus){
    _V_bus = V_bus;
}

void ThreePhaseInverter::setIabcRef(three_phase_t Iabc_ref){
    _Iabc_ref = Iabc_ref;
}

void ThreePhaseInverter::setIdqRef(dqo_t Idq_ref){
    _Idq_ref = Idq_ref;
}

void ThreePhaseInverter::setVdqRef(dqo_t Vdq_ref){
    _Vdq_ref = Vdq_ref;
}

void ThreePhaseInverter::setPowerOn(bool power_on){
    _power_on = power_on;
}

void ThreePhaseInverter::setSyncOff(){
    _sync = false;
    _sync_delay_counter = 0;
}

void ThreePhaseInverter::setMode(inverter_mode mode){
    // Reinitialize controller keeping stored parameters and timing
    // This also resets internal controller states appropriately for the selected mode.
    init(mode, _V_bus, _grid_Vpk, _w_ref, _Ts);
}

void ThreePhaseInverter::setWRef(float32_t w_ref){
    _w_ref = w_ref;
}