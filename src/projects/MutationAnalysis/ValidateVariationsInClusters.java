package src.projects.MutationAnalysis;

import java.io.IOException;
import java.io.InputStream;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.MutationAnalysis.objects.Constants;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.objects.SNP_TYPE;
import src.projects.VariationDatabase.objects.VariationRecord;


/**
 * 
 * @author alirezak
 * @version 1.0
 * 
 */



public class ValidateVariationsInClusters {

	private static final String QSUB_COMMAND = "qsub -l mem_free=4G -l mem_token=4G -b y ";
	private static String classPath; //= "/home/alirezak/workspaces/workspace/Vancouver_Package/lib/";

	private static final int MIN_SAMPLE_DEFAULT = 7;


	private static final int MAX_CLUSTER_LENGTH = 5000;

	private static final int MAX_CONSEC_VAR_DIST = 100;

	private static final int MIN_SAMPLE_IN_CLUSTER = 3;

	private static final boolean DEBUG = false;

	private ValidateVariationsInClusters(){}
	private static String confFile;
	private static String outputPath;
	private static String variationFile;
	private static String genomePath; //path to the genome sequence files.
	private static int minBaseQuality; //minimum base quality for a read to be considered.
	private static int minMappingQuality; //minimum mapping quality for a read to be considered.
	private static String user;
	private static String jarPath;
	private static int maxRunningJobs;
	
	private static HashSet <String> geneNames;
	private static Log_Buffer LB;
	private static int minSample = MIN_SAMPLE_DEFAULT;
	private static String libraryInfoFile;
	private static int maxTotalJobs;
	private static boolean clusterByPosition = false;
	private static boolean parallelProcessing = false;
	
	//private static int libraryIndex = 10; //for the standard format 

	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_CONF 		[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_IN_FILE	[ParseInput.FIELD_NAME]); //variation file
			add(ParseInput.PARAM_GENOME_PATH [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_MIN_BASE_QUAL[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_MIN_MAP_QUAL	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_LIBRARY_INFO_FILE	[ParseInput.FIELD_NAME]); //library information file: the information of the samples (eg. what cancer type, etc).

		}
	};

	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_MIN_LIBS	[ParseInput.FIELD_NAME]); //minimum samples.
			add(ParseInput.PARAM_MAX_OUTPUT	[ParseInput.FIELD_NAME]); //maximum number of reports generated.
			add(ParseInput.PARAM_GENE[ParseInput.FIELD_NAME]); //only produces alignment reports of the variations in a specified gene list.
			add(ParseInput.PARAM_CLUSTER_BY_LOCATION[ParseInput.FIELD_NAME]); //If set true, only the mutations clustered in a small region are validated.
			add(ParseInput.PARAM_PARALLEL_PROCESS[ParseInput.FIELD_NAME]); //only produces alignment reports of the variations in a specified gene list.
			add(ParseInput.PARAM_USER_NAME [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_CLASS_PATH [ParseInput.FIELD_NAME]); //path to the external classes used by the API generating the reports.
			add(ParseInput.PARAM_JAR_PATH [ParseInput.FIELD_NAME]); //path to the external classes used by the API generating the reports.
			add(ParseInput.PARAM_JAVA_PATH [ParseInput.FIELD_NAME]); //path to the java command.
			add(ParseInput.PARAM_MAX_RUNNING_JOBS [ParseInput.FIELD_NAME]); //path to the external classes used by the API generating the reports.
		}
	};
	private static String javaPath;
	private static String psqlFile;
	private static String dbName;


	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		outputPath	= 					pi.get(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]); 
		variationFile 	= 				pi.get(ParseInput.PARAM_IN_FILE		[ParseInput.FIELD_NAME]);
		libraryInfoFile 	= 			pi.get(ParseInput.PARAM_LIBRARY_INFO_FILE [ParseInput.FIELD_NAME]);
		minSample = 					Integer.valueOf(pi.get(ParseInput.PARAM_MIN_LIBS[ParseInput.FIELD_NAME]));
		if (pi.get(ParseInput.PARAM_CLUSTER_BY_LOCATION[ParseInput.FIELD_NAME]).toLowerCase().equals("false")){
			clusterByPosition = false;
		} else {
			clusterByPosition = true;
			LB.debug(" * Only the mutations clustered in a small region are tested");
		}
		geneNames = new HashSet <String> ();
		if (pi.get(ParseInput.PARAM_GENE[ParseInput.FIELD_NAME]) != null){
			geneNames.addAll((Arrays.asList(pi.get(ParseInput.PARAM_GENE[ParseInput.FIELD_NAME]).split(","))));
		} 

		maxTotalJobs = Integer.valueOf(pi.get(ParseInput.PARAM_MAX_OUTPUT	[ParseInput.FIELD_NAME]));
		if (minSample == 0){
			minSample = MIN_SAMPLE_DEFAULT;
		}

		genomePath = 					pi.get(ParseInput.PARAM_GENOME_PATH [ParseInput.FIELD_NAME]);
		minBaseQuality = Integer.valueOf(pi.get(ParseInput.PARAM_MIN_BASE_QUAL[ParseInput.FIELD_NAME]));
		minMappingQuality = Integer.valueOf(pi.get(ParseInput.PARAM_MIN_MAP_QUAL[ParseInput.FIELD_NAME]));
		confFile 	= 					pi.get(ParseInput.PARAM_CONF [ParseInput.FIELD_NAME]);
		parallelProcessing = pi.get_flag(ParseInput.PARAM_PARALLEL_PROCESS[ParseInput.FIELD_NAME]);
		user = 					pi.get(ParseInput.PARAM_USER_NAME[ParseInput.FIELD_NAME]);
		classPath = 					pi.get(ParseInput.PARAM_CLASS_PATH [ParseInput.FIELD_NAME]);
		jarPath = 					pi.get(ParseInput.PARAM_JAR_PATH [ParseInput.FIELD_NAME]);
		javaPath = 					pi.get(ParseInput.PARAM_JAVA_PATH [ParseInput.FIELD_NAME]);
		if (parallelProcessing && (user == null || classPath == null || jarPath == null || javaPath == null)){
			LB.error("need to specify the user_name, class_path and jar_path if you are running in parallel mode");
			LB.die();
		}
		maxRunningJobs = Integer.valueOf(pi.get(ParseInput.PARAM_MAX_RUNNING_JOBS[ParseInput.FIELD_NAME]));
		
		psqlFile = pi.get(ParseInput.PARAM_PSQL[ParseInput.FIELD_NAME]);
		dbName = pi.get(ParseInput.PARAM_DB_NAME[ParseInput.FIELD_NAME]);
		
		if ((psqlFile == null || dbName == null) && libraryInfoFile == null){
			LB.error("you need to specify a way to get the sample information, either through library_info_file or database");
			LB.error("at least one of the options -library_info_file or (-psql and -db_name) needs to be used");
			LB.die();
		}

	}

	private static void doValidation(){

		FileIn in = new FileIn (LB, variationFile, "", false);
		String [] line = null;
		Utils.creatDirectory(outputPath);
		String clusterName = "";
		ArrayList <VariationRecord> var = new ArrayList <VariationRecord> ();
		boolean skipCluster = false;
		int jobs = 0;
		while ((line = in.get_next())!=null){
			//reading each cluster of variation and giving it to a process.
			if (line[0].startsWith("#")){
				continue;
			}
			String [] ll = line[0].split("\t");
			if (ll.length < 2){
				//this is an empty line
				continue;
			}
			if (!line[0].startsWith("\t")){
				//this is starting of a new cluster. send the last cluster for alignment computation
				//274940:14|105398568|105399213:EXON:ABPARTS__3552        dlbcl:38(278)
				if (jobs >= maxTotalJobs){
					break;
				}

				if (!skipCluster){
					if (clusterByPosition){
						performClusterByPosition(var);
					}

					if (parallelProcessing){
						boolean inSleep = false;
						while (maxRunningJobs > 0 && getNumberOfJobsRunning(user) > maxRunningJobs){
							//wait a few seconds to avoid overworking the cpu
							if (!inSleep){
								LB.notice("More than " + maxRunningJobs + " are scheduled. Will pause untill some jobs are done before submitting new jobs");
							}
							inSleep = true;
							try {
								// ESCA-JAVA0087: wait four seconds before checking again.
								Thread.sleep(4000);
							} catch (InterruptedException e) {
								// ESCA-JAVA0265:
								e.printStackTrace();
							}
						}

						if (dispatchJob(var, clusterName)){
							jobs++;	
							// ESCA-JAVA0076:
							if (jobs % 100 == 0){
								LB.debug(jobs + " processed so far");
							}
							if (DEBUG){
								break;
							}
						}
					} else {
						if (processJobSerial(var, clusterName)){
							jobs++;	
							// ESCA-JAVA0076:
							if (jobs % 100 == 0){
								LB.debug(jobs + " processed so far");
							}
							if (DEBUG){
								break;
							}
						}
					}
				}
				var.clear();
				//LB.debug(line[0]);
				String t = ll[1].split(":")[1];
				int libCount = Integer.valueOf(t.substring(0, t.indexOf('(')));
				if (libCount < minSample){
					skipCluster = true;
					continue;
				}
				String [] l2 = ll[0].split(":");
				clusterName = libCount + "_" + l2[2] + "-" + l2[3] + "-" + l2[0];
				clusterName = clusterName.replace('/', '-');

				if (geneNames != null && geneNames.size() != 0 && !geneNames.contains(l2[3])){
					skipCluster = true;
				} else {
					skipCluster = false;
				}


			} else if(!skipCluster) {

				//#       type    chr     id      start   end     variation allele        reference       variation_type  number of cancer samples with variation number of normal samples with variation samples with variation  notes
				//       S       14      136051303       105398568       105398568       T       C       nc      1       0       A01456  

				int tagIndex = VariationRecord.getIndexVarType() + 1; //+1 is for the tab in the begging
				SNP_TYPE synTag = SNP_TYPE.UNKNOWN;
				// ESCA-JAVA0076:
				if (ll[tagIndex ].equals("nc")){
					synTag = SNP_TYPE.NON_CODING;
				} else if (ll[tagIndex ].equals("nsyn")){
					synTag = SNP_TYPE.NON_SYNOUNYMOUS;
				} else if (ll[tagIndex ].equals("syn")){
					synTag = SNP_TYPE.SYNOUNYMOUS;
				}

				String tail = "";
				for (int i = VariationRecord.getElementsCount() + 1; i<ll.length; i++){
					if (tail.length() == 0){
						tail = ll[i];
					} else {
						tail += "\t" + ll[i];
					}
				}
				int typeIndex =  VariationRecord.getIndexType() + 1;
				int chrIndex = VariationRecord.getIndexChr() + 1;
				int idIndex = VariationRecord.getIndexId() + 1;
				int startIndex = VariationRecord.getIndexStart() + 1;
				int endIndex = VariationRecord.getIndexEnd() + 1;
				int varObsIndex = VariationRecord.getIndexVarObs() + 1;
				int refObsIndex = VariationRecord.getIndexRefObs() + 1;
				int cancerCountIndex = VariationRecord.getIndexCancer() + 1;
				int normalCountIndex = VariationRecord.getIndexNormal() + 1;
				int mutatedLibInTargetSetIndex = VariationRecord.getIndexSamples() + 1;

				var.add(new VariationRecord(ll[typeIndex].charAt(0), ll[chrIndex], Integer.valueOf(ll[idIndex]),Integer.valueOf(ll[startIndex]), Integer.valueOf(ll[endIndex]),
						ll[varObsIndex], ll[refObsIndex], ll[mutatedLibInTargetSetIndex], synTag, Integer.valueOf(ll[cancerCountIndex]), Integer.valueOf(normalCountIndex), tail));
			}
		}
		LB.notice( jobs + " jobs where scheduled");
	}

	private static void performClusterByPosition(ArrayList<VariationRecord> var) {
		if (var.size() < 2){
			return;
		}
		//LB.debug("before clustering " + var.size());
		Collections.sort(var);
		ArrayList<VariationRecord> clustered = new ArrayList <VariationRecord> ();
		for (int i = 0; i < var.size(); i++){
			int j = i + 1;
			ArrayList<VariationRecord> curCluster= new ArrayList <VariationRecord> ();
			curCluster.add(var.get(i));

			HashSet <String> libs = new HashSet <String> ();
			libs.addAll(Arrays.asList(var.get(i).getLibraryIds().split(",")));
			for (; j<var.size(); j++){
				if (var.get(j).getStart() - var.get(i).getStart() < MAX_CLUSTER_LENGTH || 
						var.get(j).getStart() - var.get(j-1).getStart() < MAX_CONSEC_VAR_DIST){
					curCluster.add(var.get(j));
					libs.addAll(Arrays.asList(var.get(j).getLibraryIds().split(",")));
				} else {
					break;
				}
			}
			// ESCA-JAVA0119:
			i = j;
			if (libs.size() >= MIN_SAMPLE_IN_CLUSTER){
				//LB.debug("a cluster found");
				clustered.addAll(curCluster);
				clustered.add(null);
			}
		}
		var.clear();
		var.addAll(clustered);
		//LB.debug("after clustering " + var.size());
		//LB.die();
	}

	public static int getNumberOfJobsRunning(String user){

		int c = 0;
		StringBuffer buff = null;
		InputStream str = null;
		int jobs = 0;
		try {
			Process p = Runtime.getRuntime().exec("qstat -u " + user);
			str = p.getInputStream();
			buff = new StringBuffer();
			c = str.read();
			while(c > 0)
			{
				buff.append((char)c);
				c = str.read();
			}

			for (String l:buff.toString().split("\n")){
				if (l.contains(user)){
					jobs ++;
				}
			}
			p.destroy();

		} catch (IOException e) {
			// ESCA-JAVA0265:
			e.printStackTrace();
		} 

		return jobs;
	}

	/**
	 * dispatch a job on cluster to compute an alignment report for the variation list.
	 * @param var
	 * @param clusterName
	 * @return status
	 */
	private static boolean dispatchJob(ArrayList<VariationRecord> var,
			String clusterName) {


		if (var == null || var.size() == 0){
			return false;
		}
		Utils.creatDirectory(outputPath + "/" + clusterName);
		if (Utils.fileExists(outputPath + "/" + clusterName + "/" + clusterName + Constants.COMPLETED_FILE_EXTENTION)){
			LB.notice(outputPath + "/" + clusterName + " has been processed");
			return false;
		}
		//writing the variation file to pass to the process.
		FileOut out = new FileOut (LB, outputPath + "/" + clusterName + "/" + clusterName + Constants.VARIATION_FILE_EXTENTION, false);
		out.writeln(VariationRecord.header());
		for (VariationRecord v:var){

			/** variation file format to be used by the process
			 * S	chr	position	obs	canonical
			 * 
			 */

			if (v != null){
				out.writeln(v.toString());
			} else {
				out.writeln("");
			}
		}
		out.close();
		String CMD_PREFIX = javaPath +
		" -cp " + classPath + ":" + 
		jarPath + "/mysql-connector-java-5.1.6-bin.jar:" +
		jarPath + "/sam-1.42.jar:" +
		jarPath + "/ensj-41.jar:" +
		jarPath + "/postgresql-9.0-801.jdbc4.jar " +
		" src/projects/MutationAnalysis/ValidateVariations " +
		" -conf " + confFile +
		" -out_path " + outputPath + "/" + clusterName + "/" + clusterName + 
		" -input_file " + outputPath + "/" + clusterName + "/" + clusterName + Constants.VARIATION_FILE_EXTENTION  +
		" -genome_path " + genomePath +
		" -min_base_quality " + minBaseQuality +
		" -min_map_quality " + minMappingQuality +
		" -library_info_file " + libraryInfoFile;


		String qsubParam = " -o " + outputPath + "/" + clusterName + "/" + clusterName +  ".out" +  " -e " + outputPath + "/" + clusterName + "/" + clusterName  + ".error";


		String cmd = QSUB_COMMAND + qsubParam + " " + CMD_PREFIX;
		LB.debug("PROCESSING " + outputPath + "/" + clusterName + "/" + clusterName + Constants.VARIATION_FILE_EXTENTION);
		try {
			Process p = Runtime.getRuntime().exec(cmd);
			p.waitFor();
			//LB.die();
			return true;
		} catch (IOException e) {
			LB.error("failed to execute " + cmd);
		} catch (InterruptedException e) {
			LB.error("failed to wait for execute " + cmd);
		}


		return false;

	}

	/**
	 * dispatch a job on cluster to compute an alignment report for the variation list.
	 * @param var
	 * @param clusterName
	 * @return status
	 */
	private static boolean processJobSerial(ArrayList<VariationRecord> var,	String clusterName) {


		if (var == null || var.size() == 0){
			return false;
		}
		Utils.creatDirectory(outputPath + "/" + clusterName);
		if (Utils.fileExists(outputPath + "/" + clusterName + "/" + clusterName + Constants.COMPLETED_FILE_EXTENTION)){
			LB.notice(outputPath + "/" + clusterName + " has been processed");
			return false;
		}
		//writing the variation file to pass to the process.
		FileOut out = new FileOut (LB, outputPath + "/" + clusterName + "/" + clusterName + Constants.VARIATION_FILE_EXTENTION, false);
		out.writeln(VariationRecord.header());
		for (VariationRecord v:var){

			/** variation file format to be used by the process
			 * S	chr	position	obs	canonical
			 * 
			 */

			if (v != null){
				out.writeln(v.toString());
			} else {
				out.writeln("");
			}
		}
		out.close();

		//runMain(Log_Buffer LB, String confFile, String outputPath, String variationFile,	String libraryInfoFile, String	genomePath, int minBaseQuality, int minMappingQuality)
		ValidateVariations.runMain(LB, confFile, psqlFile, dbName, outputPath + "/" + clusterName + "/" + clusterName, 
				outputPath + "/" + clusterName + "/" + clusterName + Constants.VARIATION_FILE_EXTENTION, 
				libraryInfoFile, genomePath, minBaseQuality, minMappingQuality);

		return true;

	}

	/**
	 * In the first round of generating reports I did not annotate variations (i.e. non-coding, coding, nsyn, syn), this function will fix that. 
	 * @param var
	 * @param clusterName
	 * @return
	 */
	@SuppressWarnings("unused")
	private static boolean annotateVariations(ArrayList<VariationRecord> var,
			String clusterName) {

		//time java_cur -cp .:/home/alirezak/workspace/Vancouver_Package/classes/:../lib/mysql-connector-java-5.1.6-bin.jar:../lib/sam-1.43.jar:../lib/ensj-39.2.jar:../lib/postgresql-8.4-701.jdbc4.jar projects/SomaticFinder/AlignmentsAtVariationsInCancerSamples 
		//-psql /home/alirezak/workspace/Vancouver_Package/lib/PSQL.conf -conf /home/alirezak/workspace/Vancouver_Package/lib/constants_hg18.conf 
		//-out_path /projects/alirezak_prj/somatic_mutations/compiled.Jan.05.2012/all.variations/snps/analysis/clustering/by_type/lymphoma/alignments/GENES/LAMA5/ 
		//-input_file /projects/alirezak_prj/somatic_mutations/compiled.Jan.05.2012/all.variations/snps/analysis/clustering/by_type/lymphoma/alignments/GENES/LAMA5/lama5.vars 
		//-cancer_type dlbcl -protocol Genom

		if (var == null || var.size() == 0){
			return false;
		}

		if (!Utils.fileExists(outputPath + "/" + clusterName + "/" + clusterName + Constants.SUMMARY_FILE_EXTENTION)){
			LB.notice(outputPath + "/" + clusterName + " has not been processed");
			return false;
		}
		//writing the variation file to pass to the process.
		HashMap <String, String> snpTypeMap = new HashMap <String, String> (); 
		FileOut out = new FileOut (LB, outputPath + "/" + clusterName + "/" + clusterName + Constants.VARIATION_FILE_EXTENTION, false);
		LB.debug("processing " + outputPath + "/" + clusterName + "/" );
		for (VariationRecord v:var){

			/** variation file format to be used by the process
			 * S	chr	position	obs	canonical
			 * 
			 */

			if (v != null){
				String tag = "na";
				if (v.getSynTage() == SNP_TYPE.CODING){
					tag = "cd";
				} else if (v.getSynTage() == SNP_TYPE.NON_CODING){
					tag = "nc";
				} else if (v.getSynTage() == SNP_TYPE.NON_SYNOUNYMOUS){
					tag = "nsyn";
				} else if (v.getSynTage() == SNP_TYPE.SYNOUNYMOUS){
					tag = "syn";
				} else if (v.getSynTage() == SNP_TYPE.NON_SENSE){
					tag = "nsens";
				}

				out.writeln(v.getType() + "\t" + v.getChr() + "\t" + v.getStart() + "\t" + v.getObs() + "\t" + v.getRef() + "\t" + tag);
				snpTypeMap.put(v.getChr()+ "_" + v.getStart()  + "_" + v.getObs(), tag);
			} else {
				out.writeln("");
			}
		}
		out.close();
		FileIn in = new FileIn (LB, outputPath + "/" + clusterName + "/" + clusterName + ".summary", "\t", false);
		out = new FileOut (LB, outputPath + "/" + clusterName + "/" + clusterName + ".summary.tmp", false);
		String [] line = null;
		while ((line = in.get_next()) != null){
			if (line.length < 11 || !line[0].equals("S")){
				out.writeln(Utils.stringArrayToString(line, "\t"));
				continue;
			}
			//S	11	-1	32394392	32394392	A	T	na	-1	-1		HS1780:NORMAL
			String key = line[1] + "_" + line[3] + "_" + line[5];
			if (snpTypeMap.containsKey(key)){
				line[7] =  snpTypeMap.get(key); 
			} else {
				LB.error("The tag for " + key + " was not found");
			}
			out.writeln(Utils.stringArrayToString(line, "\t"));
		}
		out.close();
		Utils.deleteFile(outputPath + "/" + clusterName + "/" + clusterName + ".summary");
		Utils.renameFile(outputPath + "/" + clusterName + "/" + clusterName + ".summary.tmp", 
				outputPath + "/" + clusterName + "/" + clusterName + ".summary");

		return true;
	}

	public static void main(String [] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Writing Alignment Reports", "$Revision: 1.0 $");
		HashMap<String, String> Variables = null;
		try {
			Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		parse_input(Variables);		//interprets command line args.
		assert(Variables != null);
		doValidation();

		LB.close();
	}

}

