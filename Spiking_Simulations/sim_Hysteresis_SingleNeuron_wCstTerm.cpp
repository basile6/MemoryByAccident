#include "auryn.h"
#include "SixParamConnectionwConstant.h"
#include "RandStimGroup.h"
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
	std::vector<float> rule(7);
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

std::vector< std::vector< std::vector<float> > > PatternGenerator(int N_active, int neuron_id_start)
{
    std::vector< std::vector< std::vector<float> > > pat_array(1, std::vector< std::vector<float> >(N_active , std::vector<float>(2)));
	for (int ind = 0; ind < N_active; ind++){
		pat_array[0][ind][0] = ind + neuron_id_start;
		pat_array[0][ind][1] = 1;
	}
    return pat_array;
}

int main(int ac, char* av[]) {

	std::string ID = "0"; //throw exception if ID not included in the command line
    std::vector<std::string> ruleIE_str;
	std::vector<float> ruleIE(7);

    try {

        po::options_description desc("Allowed options");
        desc.add_options()
            ("ID", po::value<std:: string>(), "ID to name the monitor output files correctly")
            ("ruleIE", po::value< std::vector<std::string> >(), "plasticity rule for IE")
        ;

        po::variables_map vm;        
        po::store(po::parse_command_line(ac, av, desc), vm);
        po::notify(vm);    

        if (vm.count("ID")) {ID= vm["ID"].as<std::string>();}
		if (vm.count("ruleIE")) {ruleIE_str = vm["ruleIE"].as< std::vector<std::string> >();}
	}
	catch(std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
    catch(...) {
        std::cerr << "Exception of unknown type!\n";
    }

    ruleIE = parse_input_plasticity(ruleIE_str);

    std::string workdir = "/nfs/scistore23/vogelgrp/bconfavr/data_hysteresis/single_neuron/";
    
	int Ninp_E = 800;
	int Ninp_I = 200; 
    float rate_bg = 10;
    float rate_active_e = 100;
    float rate_active_i = 50;

	float wie = 0.4; 
    float wee = 0.1;
	float eta = 0.005;
	float wmax = 20.0;
	float sparseness = 1.0;
	
	auryn_init(ac, av, workdir.c_str(), "default", "", NONE, NONE);
	sys->quiet = true;

    IFGroup* post_neuron = new IFGroup(1);
	post_neuron->set_tau_ampa(0.005);
	post_neuron->set_tau_gaba(0.01);
	post_neuron->set_tau_nmda(0.1);
	post_neuron->set_ampa_nmda_ratio(0.3);

    // Input neurons
	RandStimGroup* stim_e = new RandStimGroup(Ninp_E, RANDOM, rate_bg);
    stim_e->set_mean_on_period(1.);
    stim_e->set_mean_off_period(0.);
	stim_e->scale = rate_active_e - rate_bg;
    stim_e->background_rate = rate_bg;
    stim_e->background_during_stimulus = true;

    RandStimGroup* stim_i = new RandStimGroup(Ninp_I, RANDOM, rate_bg);
    stim_i->set_mean_on_period(1.);
    stim_i->set_mean_off_period(0.);
	stim_i->scale = rate_active_i - rate_bg;
    stim_i->background_rate = rate_bg;
    stim_i->background_during_stimulus = true;

    std::vector< std::vector< std::vector<float> > > fam_e = PatternGenerator(100, (int) 0);
	std::vector< std::vector< std::vector<float> > > fam_i = PatternGenerator(25, (int) 0);

    std::vector< std::vector< std::vector<float> > > nov_e = PatternGenerator(100, (int) 600);
	std::vector< std::vector< std::vector<float> > > nov_i = PatternGenerator(25, (int) 150);

	// connect network
    SparseConnection* con_ee = new SparseConnection(stim_e, post_neuron, wee, sparseness, GLUT);
    SixParamConnectionwConstant* con_ie = new SixParamConnectionwConstant(stim_i,
        post_neuron,
        wie,
        sparseness,
        eta,
        ruleIE[2],
        ruleIE[3],
        ruleIE[4],
        ruleIE[5],
        ruleIE[0],
        ruleIE[1],
        ruleIE[6],
        wmax,
        GABA);

    // Monitors
	BinarySpikeMonitor* smon_post = new BinarySpikeMonitor(post_neuron , sys->fn("post.e." + ID, "spk"));
    // BinarySpikeMonitor* smon_input_e = new BinarySpikeMonitor(stim_e, sys->fn("input.e." + ID, "spk"));
    // BinarySpikeMonitor* smon_input_i = new BinarySpikeMonitor(stim_i, sys->fn("input.i." + ID, "spk"));
    WeightMonitor_wSwitch* wmon_ie = new WeightMonitor_wSwitch(con_ie, sys->fn("con_ie." + ID,"syn"), 0.1);
	wmon_ie->add_equally_spaced(200);

    // Let the network settle
    stim_e->clear_patterns();
    stim_i->clear_patterns();
    sys->run(3600);

	// Training time
	stim_e->clear_patterns();
    stim_e->load_patterns(fam_e);
    stim_e->set_mean_on_period(1000);
    stim_e->set_mean_off_period(0);
    stim_i->clear_patterns();
    stim_i->load_patterns(fam_i);
    stim_i->set_mean_on_period(1000);
    stim_i->set_mean_off_period(0);
    sys->run(60);

    const int n_breaks = 30;
	int break_durations [n_breaks] = {1, 9, 20, 30, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 60, 300, 300, 300, 300, 600, 600, 600};
    // con_ie->stdp_active = false; 

    for (int i=0; i<n_breaks; i++){ 

		////////////////////
		/// Break period ///
		////////////////////

		stim_e->clear_patterns();
        stim_i->clear_patterns();
        sys->run(break_durations[i]);

		/////////////////////
		/// Testing phase ///
		///////////////////// 

		sys->save_network_state("net" + ID); // we will revert to that state for each individual stimulus

        stim_e->clear_patterns();
        stim_e->load_patterns(fam_e);
        stim_e->set_mean_on_period(1000);
        stim_e->set_mean_off_period(0);
        stim_i->clear_patterns();
        stim_i->load_patterns(fam_i);
        stim_i->set_mean_on_period(1000);
        stim_i->set_mean_off_period(0);
        sys->run(10);	
        
		sys->load_network_state(workdir + "/net" + ID);
        
        stim_e->clear_patterns();
        stim_e->load_patterns(nov_e);
        stim_e->set_mean_on_period(1000);
        stim_e->set_mean_off_period(0);
        stim_i->clear_patterns();
        stim_i->load_patterns(nov_i);
        stim_i->set_mean_on_period(1000);
        stim_i->set_mean_off_period(0);
        sys->run(10);

		sys->load_network_state(workdir + "/net" + ID); // revert to state before begining to continue the break time seemlessly
	}

	// Done with simulation: housekeeping and returning status
	remove( (workdir + "/net" + ID + ".0.netstate").c_str() ); // remove the network state stored, important on the cluster especially

    std::cout << "cynthia" << sys->get_time() << "cynthia" << ruleIE[6];
	
	auryn_free();
	return 0;
}