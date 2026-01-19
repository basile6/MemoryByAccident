#include "auryn.h"
#include "SixParamConnection.h"
#include "RandStimGroup.h"
#include "RFConnectionSeq.h"
#include "WeightMonitor_wSwitch.h"

#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <math.h>

namespace po = boost::program_options;
using namespace auryn;


std::vector<float> parse_input_plasticity(std::vector<std::string> rule_str)
{
	// parsing the command line rule argument: (it is given as a string because multitoken() is bugged: negative numbers cause errors)
	std::vector<float> rule(6);
	std::string s = rule_str[0];
	std::string delimiter = "a";
	size_t pos = 0;
	int ct = 0;
	std::string token;

	token = s.substr(0, pos); // remove the first a (needed in case first param is negative, or is it?)
	s.erase(0, pos + delimiter.length());

	while ((pos = s.find(delimiter)) != std::string::npos) { // parse the rest of the expression
		token = s.substr(0, pos);
		rule[ct] = boost::lexical_cast<float>(token);
		s.erase(0, pos + delimiter.length());
		ct ++;
	}
	return(rule);
}

std::vector< std::vector< std::vector<float> > > PatternGenerator(int pat_num, int N_inputs)
{
    int N_inp_2D = (int) std::sqrt(N_inputs);
    int N_inp_2D_1_3 = (int) N_inp_2D/3;
    int N_inp_2D_1_7 = (int) N_inp_2D/7;
    std::vector< std::vector< std::vector<float> > > pat_array(1, std::vector< std::vector<float> >( (int) N_inputs/7 , std::vector<float>(2)));
    int start_1st_col, start_2nd_col, start_3rd_col;
    if (pat_num == 0){start_1st_col = 0; start_2nd_col = 6; start_3rd_col = 2;}
    if (pat_num == 1){start_1st_col = 1; start_2nd_col = 2; start_3rd_col = 5;}
    if (pat_num == 2){start_1st_col = 2; start_2nd_col = 4; start_3rd_col = 3;}
    if (pat_num == 3){start_1st_col = 3; start_2nd_col = 1; start_3rd_col = 1;}
    if (pat_num == 4){start_1st_col = 4; start_2nd_col = 5; start_3rd_col = 6;}
    if (pat_num == 5){start_1st_col = 5; start_2nd_col = 0; start_3rd_col = 4;}
    if (pat_num == 6){start_1st_col = 6; start_2nd_col = 3; start_3rd_col = 0;}
    
    // add neurons from the first column in input space
    int counter = 0;
    for (int i = start_1st_col*N_inp_2D_1_7; i < (start_1st_col+1)*N_inp_2D_1_7; i++){
        for (int j = 5; j < N_inp_2D_1_3 - 5; j++){
            pat_array[0][counter][0] = i*N_inp_2D+j;
            pat_array[0][counter][1] = 1;
            counter ++;
        }
    }
    // add neurons from the second column in input space
    for (int i = start_2nd_col*N_inp_2D_1_7; i < (start_2nd_col+1)*N_inp_2D_1_7; i++){
        for (int j = N_inp_2D_1_3 + 5; j < 2*N_inp_2D_1_3 - 5; j++){
            pat_array[0][counter][0] = i*N_inp_2D+j;
            pat_array[0][counter][1] = 1;
            counter ++;
        }
    }
    // add neurons from the third column in input space
    for (int i = start_3rd_col*N_inp_2D_1_7; i < (start_3rd_col+1)*N_inp_2D_1_7; i++){
        for (int j = 2*N_inp_2D_1_3 + 5; j < 3*N_inp_2D_1_3 - 5; j++){
            pat_array[0][counter][0] = i*N_inp_2D+j;
            pat_array[0][counter][1] = 1;
            counter ++;
        }
    }
    return pat_array;
}


int main(int ac, char* av[])
{
	/////////////////////////////////////////////////////////
	// Get simulation parameters from command line options //
	/////////////////////////////////////////////////////////

	std::string ID = "0";
	std::string workdir = "/nfs/scistore23/vogelgrp/bconfavr/data_hysteresis";

	std::vector<float> ruleEE(6);
	std::vector<std::string> ruleEE_str;
	std::vector<float> ruleEI(6);
	std::vector<std::string> ruleEI_str;
	std::vector<float> ruleIE(6);
	std::vector<std::string> ruleIE_str;
	std::vector<float> ruleII(6);
	std::vector<std::string> ruleII_str;

    try {
        po::options_description desc("Allowed options");
        desc.add_options()
			("ID", po::value<std:: string>(), "ID to name the monitor output files correctly")
			("ruleEE", po::value< std::vector<std::string> >(), "plasticity rule for EE, to enter as a string with separator a (start with a)")
			("ruleEI", po::value< std::vector<std::string> >(), "plasticity rule for EI")
			("ruleIE", po::value< std::vector<std::string> >(), "plasticity rule for IE")
			("ruleII", po::value< std::vector<std::string> >(), "plasticity rule for II")
        ;

        po::variables_map vm;
        po::store(po::parse_command_line(ac, av, desc), vm);

		if (vm.count("ID")) {ID= vm["ID"].as<std::string>();}
		if (vm.count("ruleEE")) {ruleEE_str = vm["ruleEE"].as< std::vector<std::string> >();}
		if (vm.count("ruleEI")) {ruleEI_str = vm["ruleEI"].as< std::vector<std::string> >();}
		if (vm.count("ruleIE")) {ruleIE_str = vm["ruleIE"].as< std::vector<std::string> >();}
		if (vm.count("ruleII")) {ruleII_str = vm["ruleII"].as< std::vector<std::string> >();}
	}
	catch(std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
    catch(...) {
        std::cerr << "Exception of unknown type!\n";
    }

	// parsing the command line rule arguments
	ruleEE = parse_input_plasticity(ruleEE_str);
	ruleEI = parse_input_plasticity(ruleEI_str);
	ruleIE = parse_input_plasticity(ruleIE_str);
	ruleII = parse_input_plasticity(ruleII_str);

	///////////////////////
	// Build the network //
	///////////////////////

	auryn_init(ac, av, workdir.c_str(), "default", "", NONE, NONE);
	sys->quiet = true;

	// handle randomness of simulation: by default random seed
	std::srand(std::time(0));
	sys->set_master_seed(std::rand());

    int NE = 4096;
	int NI = 1024;

	IFGroup* neurons_e = new IFGroup(NE);
	neurons_e->set_tau_ampa(0.005);
	neurons_e->set_tau_gaba(0.01);
	neurons_e->set_tau_nmda(0.1);
	neurons_e->set_ampa_nmda_ratio(0.3);

	IFGroup* neurons_i = new IFGroup(NI);
	neurons_i->set_tau_ampa(0.005);
	neurons_i->set_tau_gaba(0.01);
	neurons_i->set_tau_nmda(0.1);
	neurons_i->set_ampa_nmda_ratio(0.3);

	// Checker scorer to stop simulations that exceed certain firing rates
    float max_rate_checker = 100.;
	float tau_checker = 1.;
	RateChecker* cs = new RateChecker(neurons_e, 0, max_rate_checker, tau_checker);

	// External inputs to the neurons
	int N_inputs = 11025;
    float rate_poisson = 10.;
	float weight_poisson = 0.075;
	int radius = 8;
	float active_input_rate = 100.;
    
	std::vector< std::vector< std::vector<float> > > fam1 = PatternGenerator(0, N_inputs);
	std::vector< std::vector< std::vector<float> > > fam2 = PatternGenerator(1, N_inputs);
	std::vector< std::vector< std::vector<float> > > fam3 = PatternGenerator(2, N_inputs);
	std::vector< std::vector< std::vector<float> > > fam4 = PatternGenerator(3, N_inputs);
	std::vector< std::vector< std::vector<float> > > nov1 = PatternGenerator(4, N_inputs);
    std::vector< std::vector< std::vector<float> > > nov2 = PatternGenerator(5, N_inputs);
	std::vector< std::vector< std::vector<float> > > nov3 = PatternGenerator(6, N_inputs);

	float mean_on = 1;
	float mean_off = 0;
	RandStimGroup* stimgroup = new RandStimGroup(N_inputs, RANDOM, rate_poisson);
    stimgroup->set_mean_on_period(mean_on);
    stimgroup->set_mean_off_period(mean_off);
	stimgroup->scale = active_input_rate - rate_poisson;
    stimgroup->background_rate = rate_poisson;
    stimgroup->background_during_stimulus = true;

	PoissonGroup* poisson = new PoissonGroup(4096, rate_poisson);

	RFConnectionSeq* rf_con = new RFConnectionSeq(stimgroup, neurons_e, weight_poisson, radius, GLUT);
	RFConnectionSeq* rf_con_i = new RFConnectionSeq(poisson, neurons_i, weight_poisson, radius, GLUT);

	// recurrent connectivity
    float eta = 0.01;
	float wmax = 20.;
    float wee = 0.1;
	float wei = 0.1;
	float wie = 1.0;
	float wii = 1.0;
	float sparseness = 0.1;
    
	SixParamConnection* con_ee = new SixParamConnection(neurons_e,neurons_e,wee,sparseness,eta,
														ruleEE[2],ruleEE[3],ruleEE[4],ruleEE[5],ruleEE[0],ruleEE[1],wmax,GLUT);
	SixParamConnection* con_ei = new SixParamConnection(neurons_e,neurons_i,wei,sparseness,eta,
														ruleEI[2],ruleEI[3],ruleEI[4],ruleEI[5],ruleEI[0],ruleEI[1],wmax,GLUT);
	SixParamConnection* con_ie = new SixParamConnection(neurons_i,neurons_e,wie,sparseness,eta,
														ruleIE[2],ruleIE[3],ruleIE[4],ruleIE[5],ruleIE[0],ruleIE[1],wmax,GABA);
	SixParamConnection* con_ii = new SixParamConnection(neurons_i,neurons_i,wii,sparseness,eta,
														ruleII[2],ruleII[3],ruleII[4],ruleII[5],ruleII[0],ruleII[1],wmax,GABA);


	//////////////////////////////////
	/////// RUNNING THE NETWORK //////
	//////////////////////////////////

	//////////////////////////
	/// Pre-training phase ///
	//////////////////////////

	// BinarySpikeMonitor* smon_input = new BinarySpikeMonitor(stimgroup , sys->fn("input." + ID, "spk"));
	BinarySpikeMonitor* smon_e = new BinarySpikeMonitor(neurons_e , sys->fn("out.e." + ID, "spk"));
	BinarySpikeMonitor* smon_i = new BinarySpikeMonitor(neurons_i, sys->fn("out.i." + ID, "spk"));
	// SpikeMonitor* smon_e = new SpikeMonitor(neurons_e , sys->fn("out.e." + ID, "ras"), n_recorded);
	// SpikeMonitor* smon_i = new SpikeMonitor(neurons_i , sys->fn("out.i." + ID, "ras"), n_recorded_i);
	WeightMonitor_wSwitch* wmon_ee = new WeightMonitor_wSwitch(con_ee, sys->fn("con_ee." + ID,"syn"), 0.1);
	wmon_ee->add_equally_spaced(1000);
	WeightMonitor_wSwitch* wmon_ei = new WeightMonitor_wSwitch(con_ei, sys->fn("con_ei." + ID,"syn"), 0.1);
	wmon_ei->add_equally_spaced(1000);
	WeightMonitor_wSwitch* wmon_ie = new WeightMonitor_wSwitch(con_ie, sys->fn("con_ie." + ID,"syn"), 0.1);
	wmon_ie->add_equally_spaced(1000);
	WeightMonitor_wSwitch* wmon_ii = new WeightMonitor_wSwitch(con_ii, sys->fn("con_ii." + ID,"syn"), 0.1);
	wmon_ii->add_equally_spaced(1000);
    
	stimgroup->clear_patterns();
	sys->run(3600);

    // save the connectivity matrix
	con_ee->write_to_file(sys->fn("con_ee_pretrain_"+ ID,"syn"));
    con_ei->write_to_file(sys->fn("con_ei_pretrain_"+ ID,"syn"));
    con_ie->write_to_file(sys->fn("con_ie_pretrain_"+ ID,"syn"));
    con_ii->write_to_file(sys->fn("con_ii_pretrain_"+ ID,"syn"));

	//////////////////////////////////////////////////////////////////////////////////////////
	/////////////////////////// Pre training assessment of engrams ///////////////////////////
	//////////////////////////////////////////////////////////////////////////////////////////

	// turn off plasticity for that engram assessment
	con_ee->stdp_active = false;
    con_ei->stdp_active = false;
    con_ie->stdp_active = false;
    con_ii->stdp_active = false;

	float l_stim_on_pretrain = 1;
	float l_stim_off_pretrain = 1;

	sys->save_network_state("net" + ID); // we will revert to that network state for each individual stimulus presentation

	stimgroup->clear_patterns(); stimgroup->load_patterns(nov1); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_pretrain);
	stimgroup->clear_patterns(); sys->run(l_stim_off_pretrain);

	sys->load_network_state(workdir + "/net" + ID);
	stimgroup->clear_patterns(); stimgroup->load_patterns(nov2); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_pretrain);
	stimgroup->clear_patterns(); sys->run(l_stim_off_pretrain);

    	sys->load_network_state(workdir + "/net" + ID);
	stimgroup->clear_patterns(); stimgroup->load_patterns(nov3); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_pretrain);
	stimgroup->clear_patterns(); sys->run(l_stim_off_pretrain);

	sys->load_network_state(workdir + "/net" + ID);
	stimgroup->clear_patterns(); stimgroup->load_patterns(fam1); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_pretrain);
	stimgroup->clear_patterns(); sys->run(l_stim_off_pretrain);

	sys->load_network_state(workdir + "/net" + ID);
	stimgroup->clear_patterns(); stimgroup->load_patterns(fam2); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_pretrain);
	stimgroup->clear_patterns(); sys->run(l_stim_off_pretrain);

	sys->load_network_state(workdir + "/net" + ID);
	stimgroup->clear_patterns(); stimgroup->load_patterns(fam3); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_pretrain);
	stimgroup->clear_patterns(); sys->run(l_stim_off_pretrain);

	sys->load_network_state(workdir + "/net" + ID);
	stimgroup->clear_patterns(); stimgroup->load_patterns(fam4); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_pretrain);
	stimgroup->clear_patterns(); sys->run(l_stim_off_pretrain);

	sys->load_network_state(workdir + "/net" + ID); // revert to network state before individual stimulus presentation

	/// turn plasticity back on
	con_ee->stdp_active = true;
    con_ei->stdp_active = true;
    con_ie->stdp_active = true;
    con_ii->stdp_active = true;

	//////////////////////////////////////////////////////////////////////
	/////////////////////////// Training phase ///////////////////////////
	//////////////////////////////////////////////////////////////////////
    
	// 40s of training
    mean_on = 10;
	mean_off = 0;
    for (int rep_num = 0; rep_num < 40; rep_num ++){
        stimgroup->clear_patterns(); stimgroup->load_patterns(fam1); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(0.25);
		stimgroup->clear_patterns(); stimgroup->load_patterns(fam2); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(0.25);
		stimgroup->clear_patterns(); stimgroup->load_patterns(fam3); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(0.25);
		stimgroup->clear_patterns(); stimgroup->load_patterns(fam4); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(0.25);
    }

    con_ee->write_to_file(sys->fn("con_ee_endtrain_"+ ID,"syn"));
    con_ei->write_to_file(sys->fn("con_ei_endtrain_"+ ID,"syn"));
    con_ie->write_to_file(sys->fn("con_ie_endtrain_"+ ID,"syn"));
    con_ii->write_to_file(sys->fn("con_ii_endtrain_"+ ID,"syn"));
	
	//////////////////////////////////////////////////////////////////////////
	/////////////////////////// Break + Test loops ///////////////////////////
	////////////////////////////////////////////////////////////////////////// 

	const int n_breaks = 30;
 	///////////////////// Total time: 1, 10, 20, 60, 120, 300, 600, 1200, 3600 ///
	int break_durations [n_breaks] = {1, 9, 20, 30, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 300, 300, 300, 300, 600, 600, 600};
    float l_stim_on_test = 1;
    float l_stim_off_test = 1;

	for (int i=0; i<n_breaks; i++){ 

		////////////////////
		/// Break period ///
		////////////////////

		stimgroup->clear_patterns();
        sys->run(break_durations[i]);

		/////////////////////
		/// Testing phase ///
		///////////////////// 

		sys->save_network_state("net" + ID); // we will revert to that state for each individual stimulus

        con_ee->write_to_file(sys->fn("con_ee_break_" + boost::lexical_cast<string>(i) + '_' + ID,"syn"));
        con_ei->write_to_file(sys->fn("con_ei_break_" + boost::lexical_cast<string>(i) + '_' + ID,"syn"));
        con_ie->write_to_file(sys->fn("con_ie_break_" + boost::lexical_cast<string>(i) + '_' + ID,"syn"));
        con_ii->write_to_file(sys->fn("con_ii_break_" + boost::lexical_cast<string>(i) + '_' + ID,"syn"));

		stimgroup->clear_patterns(); stimgroup->load_patterns(nov1); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_test);
		stimgroup->clear_patterns(); sys->run(l_stim_off_test);
		
		sys->load_network_state(workdir + "/net" + ID);
		stimgroup->clear_patterns(); stimgroup->load_patterns(nov2); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_test);
		stimgroup->clear_patterns(); sys->run(l_stim_off_test);

		sys->load_network_state(workdir + "/net" + ID);
		stimgroup->clear_patterns(); stimgroup->load_patterns(nov3); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_test);
		stimgroup->clear_patterns(); sys->run(l_stim_off_test);

		sys->load_network_state(workdir + "/net" + ID);
		stimgroup->clear_patterns(); stimgroup->load_patterns(fam1); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_test);
		stimgroup->clear_patterns(); sys->run(l_stim_off_test);

		sys->load_network_state(workdir + "/net" + ID);
		stimgroup->clear_patterns(); stimgroup->load_patterns(fam2); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_test);
		stimgroup->clear_patterns(); sys->run(l_stim_off_test);

		sys->load_network_state(workdir + "/net" + ID);
		stimgroup->clear_patterns(); stimgroup->load_patterns(fam3); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_test);
		stimgroup->clear_patterns(); sys->run(l_stim_off_test);

		sys->load_network_state(workdir + "/net" + ID);
		stimgroup->clear_patterns(); stimgroup->load_patterns(fam4); stimgroup->set_mean_on_period(mean_on); stimgroup->set_mean_off_period(mean_off); sys->run(l_stim_on_test);
		stimgroup->clear_patterns(); sys->run(l_stim_off_test);

		sys->load_network_state(workdir + "/net" + ID); // revert to state before begining to continue the break time seemlessly
	}

	// Done with simulation: housekeeping and returning status
	remove( (workdir + "/net" + ID + ".0.netstate").c_str() ); // remove the network state stored, important on the cluster especially

	std::cout << "real simulated time: " << sys->get_time();
	auryn_free();
	return 0;
}