/*!\file:  issm_dakota.cpp
 * \brief: ISSM DAKOTA main program
 */ 

#include "./issm.h"

/*Dakota includes: */
#if defined(_HAVE_DAKOTA_) && _DAKOTA_MAJOR_ >= 6
/*Dakota >= 7: Teuchos was built without MPI, so its MPI comm header is not installed. ISSM's config.h defines HAVE_MPI (ISSM itself only uses _HAVE_MPI_), which would make Teuchos headers try to include it: undefine before including Dakota headers.*/
#if _DAKOTA_MAJOR_ >= 7
#undef HAVE_MPI
#endif
#include "ParallelLibrary.hpp"
#include "ProblemDescDB.hpp"
#include "LibraryEnvironment.hpp"
#include "OutputManager.hpp"
#include "DakotaModel.hpp"
#include "DakotaInterface.hpp"
#endif

int main(int argc,char **argv){ /*{{{*/

	#if defined(_HAVE_DAKOTA_) && _DAKOTA_MAJOR_ >= 6

	bool parallel=true;
	char* dakota_input_file=NULL;
	char* dakota_output_file = NULL;
	char* dakota_error_file = NULL;
	bool statistics=false;

	/*Define MPI_DEBUG in dakota_global_defs.cpp to cause a hold here*/
	Dakota::mpi_debug_hold();

	/*Initialize MPI: */
	ISSM_MPI_Init(&argc, &argv); // initialize MPI

	/*Recover file name for dakota input file:*/
	dakota_input_file=xNew<char>((strlen(argv[2])+strlen(argv[3])+strlen(".qmu.in")+2));
	sprintf(dakota_input_file,"%s/%s%s",argv[2],argv[3],".qmu.in");

	dakota_output_file=xNew<char>((strlen(argv[2])+strlen(argv[3])+strlen(".qmu.out")+2));
	sprintf(dakota_output_file,"%s/%s%s",argv[2],argv[3],".qmu.out");

	dakota_error_file=xNew<char>((strlen(argv[2])+strlen(argv[3])+strlen(".qmu.err")+2));
	sprintf(dakota_error_file,"%s/%s%s",argv[2],argv[3],".qmu.err");

	/*Create directory structure for model outputs:*/
	#if _SYSTEM_HAS_FMEMOPEN_ == 1
	statistics=DakotaDirStructure(argc,argv);
	#endif

	/* Parse input and construct Dakota LibraryEnvironment, performing input data checks*/
	Dakota::ProgramOptions opts;
	opts.input_file(dakota_input_file);
	opts.output_file(dakota_output_file);
	opts.error_file(dakota_error_file);

	/* Defaults constructs the MPIManager, which assumes COMM_WORLD*/
	Dakota::LibraryEnvironment env(opts);

	/* Redirect dakota_tabular.dat into the execution directory (same rootpath as outbin),
	 * so it is written alongside other output files rather than in the process CWD */
	{
		Dakota::ProblemDescDB& pdb = env.problem_description_db();
		#if _DAKOTA_MAJOR_ >= 7
		Dakota::OutputManager& om  = env.parallel_library().output_manager();
		#else
		Dakota::OutputManager& om  = pdb.parallel_library().output_manager();
		#endif
		if (om.tabularDataFlag) {
			std::string tabname = om.tabularDataFile.empty() ? "dakota_tabular.dat" : om.tabularDataFile;
			/* strip any directory component the user may have put in tabname */
			std::string::size_type slash = tabname.rfind('/');
			if (slash != std::string::npos) tabname = tabname.substr(slash + 1);
			om.tabularDataFile = std::string(argv[2]) + "/" + tabname;
		}
	}

	/* get the list of all models matching the specified model, interface, driver:*/
	/*Dakota >= 7 reports the type of a "single" model as "simulation"*/
	#if _DAKOTA_MAJOR_ >= 7
	Dakota::ModelList filt_models = env.filtered_model_list("simulation", "direct", "matlab");
	#else
	Dakota::ModelList filt_models = env.filtered_model_list("single", "direct", "matlab");
	#endif
	if (filt_models.empty()) {
		Cerr << "Error: no parallel interface plugin performed.  Check compatibility "
			<< "between parallel\n       configuration and selected analysis_driver."
			<< std::endl;
		Dakota::abort_handler(-1);
	}

	Dakota::ProblemDescDB& problem_db = env.problem_description_db();
	size_t model_index = problem_db.get_db_model_node(); // for restoration
	#if _DAKOTA_MAJOR_ >= 7
	Dakota::ParallelLibrary& parallel_lib = env.parallel_library();
	for (auto& fm : filt_models) {
		// set DB nodes to input specification for this Model
		problem_db.set_db_model_nodes(fm->model_id());

		// Retrieve the currently active analysisComm from the Model and plug in our derived Interface
		const MPI_Comm& analysis_comm = fm->analysis_comm();
		fm->derived_interface(std::make_shared<SIM::IssmParallelDirectApplicInterface>(problem_db, parallel_lib, analysis_comm, argc, argv));
	}
	#else
	Dakota::ModelLIter ml_iter;
	for (ml_iter = filt_models.begin(); ml_iter != filt_models.end(); ++ml_iter) {
		// set DB nodes to input specification for this Model
		problem_db.set_db_model_nodes(ml_iter->model_id());

		Dakota::Interface& model_interface = ml_iter->derived_interface();

		// retrieve the currently active analysisComm from the Model.
		const MPI_Comm& analysis_comm = ml_iter->analysis_comm();

		// don't increment ref count since no other envelope shares this letter
		model_interface.assign_rep(new
				SIM::IssmParallelDirectApplicInterface(problem_db, analysis_comm, argc, argv), false);
	}
	#endif
	problem_db.set_db_model_nodes(model_index);            // restore

	/* Execute the environment:*/
	env.execute();

	/* Run statistics if requested:*/
	#if _SYSTEM_HAS_FMEMOPEN_ == 1
	if(statistics)DakotaStatistics(argc,argv);
	#endif

	/*free allocations:*/
	xDelete<char>(dakota_input_file);
	xDelete<char>(dakota_output_file);
	xDelete<char>(dakota_error_file);

	/*Return unix success: */
	return 0; 
	#else 
	Cout <<  "ISSM Dakota executable was compiled without support of Dakota! Will just return now!" << "\n";
	return 1;
	#endif

} /*}}}*/
