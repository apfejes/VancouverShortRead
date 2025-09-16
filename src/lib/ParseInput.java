package src.lib;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.ioInterfaces.Log_Buffer;


/**
 * ParseInput - a class for parsing input.
 * @author afejes
 * @version $Revision: 3717 $
 */
public class ParseInput {

	// ESCA-JAVA0116:
	
	
	private static final String TYPE_FLAG   = "flag";
	private static final String TYPE_FLOAT = "float";
	private static final String TYPE_INT = "int";
	private static final String TYPE_STRING = "String";
	private static final String TYPE_STRING_ARRAY = "String_Array";
	
													// parm				description			  num default type		
	public static final String[] PARAM_HELP 		= {"help",			"Help Parameter    ", "0", null, TYPE_FLAG};
	public static final String[] PARAM_SAMPLEDB 	= {"sampledb",		"Use Sample DB     ", "0", "false", TYPE_FLAG};
	public static final String[] PARAM_PSQL 		= {"psql",			"PSQL conf file    ", "1", null, TYPE_STRING};
	public static final String[] PARAM_DB_NAME 		= {"db_name",		"PSQL db name      ", "1", null, TYPE_STRING};
	public static final String[] PARAM_CONF 		= {"conf",			"Ens conf file     ", "1", null, TYPE_STRING};
	public static final String[] PARAM_OUT_PATH 	= {"out_path",  	"Output path       ", "1", null, TYPE_STRING};
	public static final String[] PARAM_IN_PATH 		= {"input_path",  	"Input path        ", "1", null, TYPE_STRING};
	public static final String[] PARAM_OUT_FILE 	= {"out_file",  	"Output file       ", "1", null, TYPE_STRING};
	public static final String[] PARAM_OUT_FILE2 	= {"out_file2",  	"2nd Output file   ", "1", null, TYPE_STRING};
	public static final String[] PARAM_IN_FILE	 	= {"input_file",  	"Input file        ", "1", null, TYPE_STRING};
	public static final String[] PARAM_AUX_PATH 	= {"aux_path",  	"Path to auxilary files   ", "1", null, TYPE_STRING};
	public static final String[] PARAM_FORMAT	 	= {"format",  		"File format used  ", "1", "bed", TYPE_STRING};
	public static final String[] PARAM_LIB 			= {"library",		"Library Name      ", "1", null, TYPE_STRING};
	public static final String[] PARAM_LIB2 		= {"library2",		"2nd Library Name  ", "1", null, TYPE_STRING};
	public static final String[] PARAM_NAME		 	= {"name",			"Dataset Name      ", "1", null, TYPE_STRING};
	public static final String[] PARAM_GENE			= {"gene",			"Gene Name(s)      ", "N", null, TYPE_STRING};
	public static final String[] PARAM_CHROMOSOME	= {"chromosome",	"Chromosome        ", "1", null, TYPE_STRING};
	public static final String[] PARAM_SAMPLES		= {"samples",		"Samples           ", "N", null, TYPE_STRING_ARRAY};
	public static final String[] PARAM_CONTROLS		= {"controls",		"Controls          ", "N", null, TYPE_STRING_ARRAY};
	public static final String[] PARAM_TRANSCRIPTS	= {"transcripts",	"Transcr. samples  ", "N", null, TYPE_STRING_ARRAY};
	public static final String[] PARAM_MINOBS 		= {"min_obs",		"Minimum # obs.    ", "1", "0",  TYPE_INT};
	public static final String[] PARAM_MAXOBS 		= {"max_obs",		"Maximum # obs.    ", "1", "0",  TYPE_INT};
	public static final String[] PARAM_MINCOV		= {"min_cov",		"Minimum coverage  ", "1", "0",  TYPE_INT};
	public static final String[] PARAM_MINOBS_CAN 	= {"min_obs_cancer","Min # obs. cancer ", "1", "0",  TYPE_INT};
	public static final String[] PARAM_MINOBS_NOR 	= {"min_obs_normal","Min # obs. normal ", "1", "0",  TYPE_INT};
	public static final String[] PARAM_MAX_NORMALS	= {"max_normals",	"Max normals       ", "1", "0",  TYPE_INT};
	public static final String[] PARAM_WINDOW		= {"window",		"Window size       ", "1", "0",  TYPE_INT};
	public static final String[] PARAM_MIN_QUAL		= {"min_quality",	"Minimum quality   ", "1", "-1", TYPE_INT};
	public static final String[] PARAM_MIN_BASE_QUAL		= {"min_base_quality",	"Minimum base quality   ", "1", "-1", TYPE_INT};
	public static final String[] PARAM_MIN_MAP_QUAL		= {"min_map_quality",	"Minimum mapping quality   ", "1", "-1", TYPE_INT};
	public static final String[] PARAM_DBSNP_VER 	= {"dbsnp",			"dbsnp version     ", "1", "130",TYPE_INT};
	public static final String[] PARAM_START 		= {"start",			"Start             ", "1", "0",	 TYPE_INT};
	public static final String[] PARAM_END			= {"end",			"End               ", "1", "0",  TYPE_INT};
	public static final String[] PARAM_SNPID		= {"snpid",			"SNP id            ", "1", "-1",  TYPE_INT};
	public static final String[] PARAM_MINPERCENT 	= {"min_percent",	"Minimum percent   ", "1", "0",  TYPE_FLOAT};
	public static final String[] PARAM_PERCENT_DIFF	= {"percent_diff",	"% difference      ", "1", "0",  TYPE_FLOAT};
	public static final String[] PARAM_MAX_NORM_RAT	= {"max_normal_r",	"Ratio max normals ", "1", "0",  TYPE_FLOAT};
	
	public static final String[] PARAM_DROP_NORMALS	= {"drop_normals",	"Drop Normals      ", "0", "false", TYPE_FLAG};
	public static final String[] PARAM_HOMOZYGOUS	= {"homozygous",	"Homozygous        ", "0", "false", TYPE_FLAG};
	public static final String[] PARAM_MIN_LIBS = {"min_libs",	"Min #libs containing variation", "1", "0", TYPE_INT};

	public static final String[] PARAM_CANCER_GROUP = {"cancer_group_file",  "Cancer group file        ", "1", null, TYPE_STRING};
	public static final String[] PARAM_PROTOCOL = {"protocol",  "Sequencing protocol ", "1", null, TYPE_STRING};

    public static final String[] PARAM_CHR = {"chr", "target chromosome ", "1", null, TYPE_STRING};

	/** specific for Get_all_cancer_SNPs_percent_diff */
	public static final String[] PARAM_PC_DIFF 		= {"percent_diff",	"% difference      ", "1", "0", TYPE_FLOAT}; 
	public static final String[] PARAM_MIN_COVERAGE = {"min_coverage",	"Minimum coverage ", "1", "-1", TYPE_INT};
	public static final String[] PARAM_MIN_COVERAGE_CHANGE = {"min_coverage_change",	"Minimum coverage change ratio", "1", "0", 
		TYPE_FLOAT};
	public static final String[] PARAM_IN_FILE1	 	= {"input_file1",  	"Input file 1       ", "1", null, TYPE_STRING};
	public static final String[] PARAM_IN_FILE2	 	= {"input_file2",  	"Input file 2       ", "1", null, TYPE_STRING};
	public static final String[] PARAM_TARGET_REGIONS = {"target_regions",  	"Target region file       ", "1", null, 
		TYPE_STRING};
	public static final String[] PARAM_TARGET_REGION_TYPE = {"target_region_type", "Target region type (eg. intron, exon)  ",
		"1", null, TYPE_STRING};
	public static final String[] PARAM_POSITION	= {"position",			"A Genomic Position	", "1", "-1",	 TYPE_INT};
	public static final String[] PARAM_SNP_OBS	= {"snp_obs",		"SNP Observation	", "1", " ", TYPE_STRING};
	public static final String[] PARAM_CANONICAL= {"canonical",		"Canonical Base	", "1", " ", TYPE_STRING};
	public static final String[] PARAM_SNP_TYPE	= {"snp_type",		"SNP type (i.e. synonymous, etc)", "1", null, TYPE_STRING};
	public static final String[] PARAM_CANCER_TYPE = {"cancer_type", "Cancer type to process (i.e. lymphoma, etc)", "1", "all", 
		TYPE_STRING};
	
	public static final String[] PARAM_MAX_VAR_OUT = {"max_var_out",		"Reporting top n variations ", "1", "100" , TYPE_INT};
	public static final String[] PARAM_ID= {"id",		"Any general id", "1", "0" , TYPE_INT};
	public static final String[] PARAM_MAX_OUTPUT = {"max_output",		"Producing top n ouputs ", "1", "1000" , TYPE_INT};
	public static final String[] PARAM_MAX_PVALUE = {"max_pvalue",	"max p-value of output ", "1", "0.05", TYPE_FLOAT};
	public static final String[] PARAM_HTML_PATH = {"html_path",  	"Path to a set of HTML files ", "1", null, TYPE_STRING};
	public static final String[] PARAM_VARIATION_PATH = {"var_path",  	"Path to a list of annotated variations ", "1", null, TYPE_STRING};
	public static final String[] PARAM_USEDB	= {"usedb",	"Use database to annotate", "0", "false", TYPE_FLAG};
	public static final String[] PARAM_DBSNP_VERS 	= {"dbsnps",			"dbsnp versions     ", "1", "130_129",TYPE_STRING};
	public static final String[] PARAM_LIBRARY_FILE	= {"library_file",  	"A list of library ids", "1", null, TYPE_STRING};
	public static final String[] PARAM_LIBRARY_INFO_FILE	= {"library_info_file",  	"A list of library ids along with their information (i.e. cancer type, etc)", "1", null, TYPE_STRING};
	public static final String[] PARAM_CONTROL_LIBRARY_INFO_FILE	= {"control_library_info_file",  	"A list of library ids along with their information (i.e. cancer type, etc)", "1", null, TYPE_STRING};
	public static final String[] PARAM_CLUSTER_BY_LOCATION = {"cluster_by_location",	"Cluster the variations by location", "0", "false", TYPE_FLAG};
	public static final String[] PARAM_UCSC_PATH = {"ucsc_path",	"Path to UCSC track files", "1", null, TYPE_STRING};
	public static final String[] PARAM_UCSC_URL = {"ucsc_url",	"UCSC URL", "1", null, TYPE_STRING};
	public static final String[] PARAM_MULTIPLE_TEST = {"mulitple_tests",		"Number of multiple tests", "1", "1" , TYPE_INT};
	public static final String[] PARAM_BIOMART_FILE = {"biomart_file",	"Path to Biomart flat file", "1", null, TYPE_STRING};
	public static final String[] PARAM_GENOME_VER = {"genome",	"Version of the genome (eg. hg18)", "1", null, TYPE_STRING};
	public static final String[] PARAM_SNP_PATH = {"snp_path",	"Path to SNP files", "1", null, TYPE_STRING};
	public static final String[] PARAM_INDEL_PATH = {"indel_path",	"Path to Indel file", "1", null, TYPE_STRING};
	public static final String[] PARAM_BATCH_SIZE = {"batch_size",	"The number of elements to be processed as a batch", "1", "1000", TYPE_INT};
	public static final String[] PARAM_CLASS_PATH = {"class_path",	"Path to a set of classes used by an API", "1", null, TYPE_STRING};
	public static final String[] PARAM_JAR_PATH = {"jar_path",	"Path to the jar files", "1", null, TYPE_STRING};
	public static final String[] PARAM_JAVA_PATH = {"java_path",	"Path to java command", "1", null, TYPE_STRING};
	public static final String[] PARAM_GENOME_PATH = {"genome_path",	"The path to the genome sequence files (DNA)", "1", null, TYPE_STRING};
	public static final String[] PARAM_ANNOT_DB_NAME 		= {"annot_db",		"PSQL annotation db name      ", "1", null, TYPE_STRING};
	public static final String[] PARAM_USER_NAME = {"user_name",		"User name on cluster ", "1", null, TYPE_STRING};
	public static final String[] PARAM_CANCER_TYPES = {"cancer_types", "List of cancer types to process (i.e. lymphoma, etc)", "N", "all", TYPE_STRING_ARRAY};
	public static final String[] PARAM_CANCER_CLASSIFY_FIELD = {"classify_field",		"The cancer type classifying field (eg. type, sub_type, tissue)", "1", null, TYPE_STRING};
	public static final String[] PARAM_ANNOT_INFO_FILE= {"info_file",		"File containing the information regarding the source of annotation", "1", null, TYPE_STRING};
	public static final String[] PARAM_ANNOT_TYPE_NAME= {"annot_type_name",		"Annotation type name", "1", null, TYPE_STRING};
	public static final String[] PARAM_PROCESS_DIR = {"proc_dir",	"Process all the files in the directory", "0", "false", TYPE_FLAG};
	public static final String[] PARAM_ANNOT_TYPE_DESC= {"annot_type_desc",		"Annotation type description", "1", "", TYPE_STRING};
	public static final String[] PARAM_ANNOT_AUGMENT= {"augment",	"Augment new annotations to the existing set.", "0", "false", TYPE_FLAG};
	public static final String[] PARAM_MAX_RECURRENT = {"max_rec",	"Filter snv's that occur in more than the specified samples (0 means don't filter)", "1", "0", TYPE_INT};
	public static final String[] PARAM_FILTER_NORMAL_VARIANTS= {"filter_normal_var",	"Filter snv's that occur in matched normals", "0", "false", TYPE_FLAG};
	public static final String[] PARAM_REPORT_NONCODING_INDELS= {"report_noncoding_indels",	"Reports non-coding indels as well", "0", "false", TYPE_FLAG};
	public static final String[] PARAM_EXTERNAL_VARIANTS_FILE= {"external_variants_file",		"Path to the external variations file", "1", "", TYPE_STRING};
	public static final String[] PARAM_EXTERNAL_VARIANTS_FORMAT= {"external_variants_format",		"The external variations file format", "1", "", TYPE_STRING};
	public static final String[] PARAM_SAMPLE_NUM	= {"sample_num",	"number of samples", "1", "0", TYPE_INT};
	public static final String[] PARAM_INCLUDE_SHM = {"includeshm",	"Include SHM analysis", "0", "false", TYPE_FLAG};
	public static final String[] PARAM_UCSC_GENE_FILE= {"ucsc_gene_file",		"The UCSC gene file", "1", null, TYPE_STRING};
	public static final String[] PARAM_NORMAL_SAMPLE_NUM	= {"normal_sample_num",	"total number of normal samples", "1", "0", TYPE_INT};
	public static final String[] PARAM_REPEAT_FILE= {"repeat_file",		"Path the the UCSC repeat mask file", "1", null, TYPE_STRING};
	public static final String[] PARAM_INCLUDE_GENE_EXPRESSION = {"include_geneexpr",	"Include Gene expression data", "0", "false", TYPE_FLAG};
	public static final String[] PARAM_RNA_DATA_PATH= {"rna_data_path",		"Path to the RNA data", "1", null, TYPE_STRING};
	public static final String[] PARAM_REGION_TYPE = {"region_type",		"Type of the target region (eg. TFBS, etc)", "1", null, TYPE_STRING};
	public static final String[] PARAM_MIN_VARIATION = {"min_var",	"minimum number of variations in a region", "1", "0", TYPE_INT};
	public static final String[] PARAM_K = {"k",	"number of clusters in kmeans", "1", "5", TYPE_INT};
	public static final String[] PARAM_MAX_ITR = {"max_itr",	"maximum iterations in kmeans", "1", "100", TYPE_INT};
	public static final String[] PARAM_DBSNP_VAR_FILE = {"dbsnp_file",		"Path to the dbsnp variations file", "1", null, TYPE_STRING};
	public static final String[] PARAM_CLINVAR_FILE = {"clinvar_file",		"Path to the clinically related variations file", "1", null, TYPE_STRING};
	public static final String[] PARAM_1000_GENOME_VAR_FILE = {"tho_genome",		"Path to the 1000 genome variations file", "1", null, TYPE_STRING};
	public static final String[] PARAM_REGION = {"region",		"A genomic region with format chr:start-end", "1", null, TYPE_STRING};
	public static final String[] PARAM_MAX_VAR_DIST = {"max_var_dist",	"maximum distance between adjacent variations in a cluster", "1", "1000", TYPE_INT};
	public static final String[] PARAM_PARALLEL_PROCESS = {"parallel",	"Peform parallel processing", "0", "false", TYPE_FLAG};
	public static final String[] PARAM_MAX_RUNNING_JOBS = {"max_running_jobs",	"maximum number of concurrently running jobs", "1", "0", TYPE_INT};
	public static final String[] PARAM_EXACT_MATCHING = {"exact_matching",	"Peform exact matching of indel coordinates", "0", "false", TYPE_FLAG};
	public static final String[] PARAM_SOMATIC_MUTATION_RATE = {"somatic_mutation_rate",	"Geone wide somatic mutation rate", "1", "0.0000033", TYPE_FLOAT};
	public static final String[] PARAM_SKIP_SNP_TYPES = {"skip_snp_types",	"Skip calculating the type of SNPs (i.e. snyonymous, non-synonymous or non-coding", "0", "false", TYPE_FLAG};
	
	/** Accessors for the fields */
	public static final int FIELD_NAME = 0;
	private static final int FIELD_DESC = 1;
	private static final int FIELD_VARS = 2;
	private static final int FIELD_DEFAULT = 3;
	private static final int FIELD_TYPE = 4;
	
	
	/**
	 * PARAM_INT holds the number of expected parameters for each variable
	 */
	public static final HashMap<String, String[]> PARAMETERS = new HashMap<String, String[]>() {
		private static final long serialVersionUID = 4218803122875498142L;
		

	{
			put(PARAM_HELP[FIELD_NAME],  		PARAM_HELP);
			put(PARAM_SAMPLEDB[FIELD_NAME], 	PARAM_SAMPLEDB);
			put(PARAM_PSQL[FIELD_NAME],			PARAM_PSQL);
			put(PARAM_DB_NAME[FIELD_NAME],		PARAM_DB_NAME);
			put(PARAM_CONF[FIELD_NAME],  		PARAM_CONF);
			put(PARAM_OUT_PATH[FIELD_NAME],   	PARAM_OUT_PATH);
			put(PARAM_IN_PATH[FIELD_NAME],   	PARAM_IN_PATH);
			put(PARAM_OUT_FILE[FIELD_NAME],   	PARAM_OUT_FILE);
			put(PARAM_OUT_FILE2[FIELD_NAME],   	PARAM_OUT_FILE2);
			put(PARAM_IN_FILE[FIELD_NAME],		PARAM_IN_FILE);
			put(PARAM_IN_PATH[FIELD_NAME],		PARAM_IN_PATH);
			put(PARAM_FORMAT[FIELD_NAME],		PARAM_FORMAT);
			put(PARAM_LIB[FIELD_NAME],  		PARAM_LIB);
			put(PARAM_LIB2[FIELD_NAME],  		PARAM_LIB2);
			put(PARAM_NAME[FIELD_NAME],			PARAM_NAME);
			put(PARAM_GENE[FIELD_NAME],			PARAM_GENE);
			put(PARAM_CHROMOSOME[FIELD_NAME],	PARAM_CHROMOSOME);
			put(PARAM_SAMPLES[FIELD_NAME],  	PARAM_SAMPLES);
			put(PARAM_CONTROLS[FIELD_NAME],  	PARAM_CONTROLS);
			put(PARAM_TRANSCRIPTS[FIELD_NAME],  PARAM_TRANSCRIPTS);
			put(PARAM_MINOBS[FIELD_NAME],		PARAM_MINOBS);
			put(PARAM_MAXOBS[FIELD_NAME],		PARAM_MAXOBS);
			put(PARAM_MINCOV[FIELD_NAME],		PARAM_MINCOV);
			put(PARAM_MINOBS_CAN[FIELD_NAME],	PARAM_MINOBS_CAN);		
			put(PARAM_MINOBS_NOR[FIELD_NAME],	PARAM_MINOBS_NOR);
			put(PARAM_MAX_NORMALS[FIELD_NAME],	PARAM_MAX_NORMALS);
			put(PARAM_WINDOW[FIELD_NAME],		PARAM_WINDOW);
			put(PARAM_MIN_QUAL[FIELD_NAME],		PARAM_MIN_QUAL);
			put(PARAM_MIN_BASE_QUAL[FIELD_NAME],	PARAM_MIN_BASE_QUAL);
			put(PARAM_MIN_MAP_QUAL[FIELD_NAME],	PARAM_MIN_MAP_QUAL);
			put(PARAM_DBSNP_VER[FIELD_NAME],	PARAM_DBSNP_VER);
			put(PARAM_START[FIELD_NAME],		PARAM_START);
			put(PARAM_END[FIELD_NAME],			PARAM_END);
			put(PARAM_SNPID[FIELD_NAME],		PARAM_SNPID);
			put(PARAM_MINPERCENT[FIELD_NAME],	PARAM_MINPERCENT);
			put(PARAM_AUX_PATH[FIELD_NAME],		PARAM_AUX_PATH);
			put(PARAM_PERCENT_DIFF[FIELD_NAME],	PARAM_PERCENT_DIFF);
			put(PARAM_MAX_NORM_RAT[FIELD_NAME],	PARAM_PERCENT_DIFF);
			put(PARAM_DROP_NORMALS[FIELD_NAME], PARAM_DROP_NORMALS);
			put(PARAM_HOMOZYGOUS[FIELD_NAME], 	PARAM_HOMOZYGOUS);
			put(PARAM_MIN_LIBS[FIELD_NAME],		PARAM_MIN_LIBS);
			put(PARAM_CANCER_GROUP[FIELD_NAME],	PARAM_CANCER_GROUP);
			put(PARAM_PROTOCOL[FIELD_NAME],   	PARAM_PROTOCOL);
			put(PARAM_MIN_COVERAGE[FIELD_NAME],	PARAM_MIN_COVERAGE);
			put(PARAM_MIN_COVERAGE_CHANGE[FIELD_NAME],		PARAM_MIN_COVERAGE_CHANGE);
			put(PARAM_IN_FILE1[FIELD_NAME],		PARAM_IN_FILE1);
			put(PARAM_IN_FILE2[FIELD_NAME],		PARAM_IN_FILE2);
			put(PARAM_TARGET_REGIONS[FIELD_NAME],			PARAM_TARGET_REGIONS);
			put(PARAM_TARGET_REGION_TYPE[FIELD_NAME],		PARAM_TARGET_REGION_TYPE);
            put(PARAM_CHR[FIELD_NAME],  PARAM_CHR);
			
			put(PARAM_POSITION	[FIELD_NAME],	PARAM_POSITION	);
			put(PARAM_SNP_OBS	[FIELD_NAME],	PARAM_SNP_OBS);
			put(PARAM_CANONICAL[FIELD_NAME],	PARAM_CANONICAL);
			put(PARAM_SNP_TYPE [FIELD_NAME],	PARAM_SNP_TYPE);
			put(PARAM_MAX_VAR_OUT [FIELD_NAME],	PARAM_MAX_VAR_OUT);
			put(PARAM_CANCER_TYPE [FIELD_NAME],	PARAM_CANCER_TYPE);
			put(PARAM_ID	[FIELD_NAME],		PARAM_ID);
			put(PARAM_MAX_OUTPUT [FIELD_NAME],		PARAM_MAX_OUTPUT);
			put(PARAM_MAX_PVALUE [FIELD_NAME],		PARAM_MAX_PVALUE);
			put(PARAM_HTML_PATH [FIELD_NAME],		PARAM_HTML_PATH);
			put(PARAM_VARIATION_PATH [FIELD_NAME],		PARAM_VARIATION_PATH);
			put(PARAM_USEDB[FIELD_NAME], 	PARAM_USEDB);
			put(PARAM_DBSNP_VERS[FIELD_NAME], 	PARAM_DBSNP_VERS);
			put(PARAM_LIBRARY_FILE[FIELD_NAME], 	PARAM_LIBRARY_FILE);
			put(PARAM_LIBRARY_INFO_FILE[FIELD_NAME], 	PARAM_LIBRARY_INFO_FILE);
			put(PARAM_CONTROL_LIBRARY_INFO_FILE[FIELD_NAME], 	PARAM_CONTROL_LIBRARY_INFO_FILE);
			put(PARAM_CLUSTER_BY_LOCATION[FIELD_NAME], PARAM_CLUSTER_BY_LOCATION);
			put(PARAM_UCSC_PATH[FIELD_NAME], PARAM_UCSC_PATH);
			put(PARAM_UCSC_URL[FIELD_NAME], PARAM_UCSC_URL);
			put(PARAM_MULTIPLE_TEST[FIELD_NAME], PARAM_MULTIPLE_TEST);
			put(PARAM_BIOMART_FILE[FIELD_NAME], PARAM_BIOMART_FILE);
			put(PARAM_GENOME_VER[FIELD_NAME], PARAM_GENOME_VER);
			put(PARAM_SNP_PATH[FIELD_NAME], PARAM_SNP_PATH);
			put(PARAM_INDEL_PATH[FIELD_NAME], PARAM_INDEL_PATH);
			put(PARAM_BATCH_SIZE[FIELD_NAME], PARAM_BATCH_SIZE);
			put(PARAM_CLASS_PATH[FIELD_NAME], PARAM_CLASS_PATH);
			put(PARAM_GENOME_PATH[FIELD_NAME], PARAM_GENOME_PATH);
			put(PARAM_ANNOT_DB_NAME[FIELD_NAME], PARAM_ANNOT_DB_NAME);
			put(PARAM_USER_NAME[FIELD_NAME], PARAM_USER_NAME);
			put(PARAM_CANCER_TYPES[FIELD_NAME], PARAM_CANCER_TYPES);
			put(PARAM_CANCER_CLASSIFY_FIELD[FIELD_NAME], PARAM_CANCER_CLASSIFY_FIELD);
			put(PARAM_ANNOT_INFO_FILE[FIELD_NAME], PARAM_ANNOT_INFO_FILE);
			put(PARAM_ANNOT_TYPE_NAME[FIELD_NAME], PARAM_ANNOT_TYPE_NAME);
			put(PARAM_PROCESS_DIR[FIELD_NAME], PARAM_PROCESS_DIR);
			put(PARAM_ANNOT_TYPE_DESC[FIELD_NAME], PARAM_ANNOT_TYPE_DESC);
			put(PARAM_ANNOT_AUGMENT[FIELD_NAME], PARAM_ANNOT_AUGMENT);
			put(PARAM_MAX_RECURRENT[FIELD_NAME], PARAM_MAX_RECURRENT);
			put(PARAM_FILTER_NORMAL_VARIANTS[FIELD_NAME], PARAM_FILTER_NORMAL_VARIANTS);
			put(PARAM_REPORT_NONCODING_INDELS[FIELD_NAME], PARAM_REPORT_NONCODING_INDELS);
			put(PARAM_EXTERNAL_VARIANTS_FILE[FIELD_NAME], PARAM_EXTERNAL_VARIANTS_FILE);
			put(PARAM_EXTERNAL_VARIANTS_FORMAT[FIELD_NAME], PARAM_EXTERNAL_VARIANTS_FILE);
			put(PARAM_SAMPLE_NUM[FIELD_NAME], PARAM_SAMPLE_NUM);
			put(PARAM_INCLUDE_SHM[FIELD_NAME], PARAM_INCLUDE_SHM);
			put(PARAM_UCSC_GENE_FILE[FIELD_NAME], PARAM_UCSC_GENE_FILE);
			put(PARAM_NORMAL_SAMPLE_NUM	[FIELD_NAME], PARAM_NORMAL_SAMPLE_NUM);
			put(PARAM_REPEAT_FILE[FIELD_NAME], PARAM_REPEAT_FILE);
			put(PARAM_INCLUDE_GENE_EXPRESSION[FIELD_NAME], PARAM_INCLUDE_GENE_EXPRESSION);
			put(PARAM_RNA_DATA_PATH[FIELD_NAME], PARAM_RNA_DATA_PATH);
			put(PARAM_REGION_TYPE[FIELD_NAME], PARAM_REGION_TYPE);
			put(PARAM_MIN_VARIATION[FIELD_NAME], PARAM_MIN_VARIATION);
			put(PARAM_K[FIELD_NAME], PARAM_K);
			put(PARAM_MAX_ITR[FIELD_NAME], PARAM_MAX_ITR);
			put(PARAM_DBSNP_VAR_FILE [FIELD_NAME], PARAM_DBSNP_VAR_FILE );
			put(PARAM_CLINVAR_FILE [FIELD_NAME], PARAM_CLINVAR_FILE );
			put(PARAM_1000_GENOME_VAR_FILE[FIELD_NAME], PARAM_1000_GENOME_VAR_FILE);
			put(PARAM_REGION[FIELD_NAME], PARAM_REGION);
			put(PARAM_MAX_VAR_DIST[FIELD_NAME], PARAM_MAX_VAR_DIST);
			put(PARAM_PARALLEL_PROCESS[FIELD_NAME], PARAM_PARALLEL_PROCESS);
			put(PARAM_JAR_PATH[FIELD_NAME], PARAM_JAR_PATH);
			put(PARAM_JAVA_PATH[FIELD_NAME], PARAM_JAVA_PATH);
			put(PARAM_MAX_RUNNING_JOBS[FIELD_NAME], PARAM_MAX_RUNNING_JOBS);
			put(PARAM_EXACT_MATCHING[FIELD_NAME], PARAM_EXACT_MATCHING);
			put(PARAM_SOMATIC_MUTATION_RATE[FIELD_NAME], PARAM_SOMATIC_MUTATION_RATE);
			put(PARAM_SKIP_SNP_TYPES[FIELD_NAME], PARAM_SKIP_SNP_TYPES);
			
	}};
	
	
	private static Log_Buffer LB = null;

	private ArrayList<String> opt_parameters;
	private ArrayList<String> req_parameters;
	private HashMap<String, String> input;
	
	public ParseInput(Log_Buffer log_buffer, ArrayList<String> req_param, ArrayList<String> opt_param) {
		LB = log_buffer;
		boolean quit = false;
		req_parameters = new ArrayList<String>();
		opt_parameters = new ArrayList<String>();
		for (String s : req_param) {
			if (!PARAMETERS.containsKey(s)) {
				LB.error(s + " is not a known parameter for ParseInput");
				quit = true;
			}
			req_parameters.add(s);
		}
		for (String s : opt_param) {
			if (!PARAMETERS.containsKey(s)) {
				LB.error(s + " is not a known parameter for ParseInput");
				quit = true;
			}
			opt_parameters.add(s);
		}
		if (quit) {
			LB.error("Unknown parameters detected while setting up parse Input.  Quitting.");
			LB.die();
		}
		input = new HashMap<String, String>();
	}
	
	
	
	private void usage() {
		LB.notice("This program requires the following parameters:");
		for (String s : req_parameters) {
			LB.notice("-" + s);
		}
		LB.notice("This program accepts the following parameters:");
		for (String s : opt_parameters) {
			LB.notice("-" + s);
		}
		LB.die();
	}
	
		
	private boolean test(String p) {
		if (input.containsKey(p)) {
			String[] p_details = PARAMETERS.get(p);
			try {	
				if (p_details[FIELD_TYPE].equalsIgnoreCase(TYPE_STRING)) {
					return true;
				} else if (p_details[FIELD_TYPE].equalsIgnoreCase(TYPE_STRING_ARRAY)) {
					if (input.get(p) == null) {
						return true;
					}
					String[] tmp = input.get(p).split(",");
					if (tmp.length == 0) {
						LB.error("String array for parameter -"  + p + " failed: " + input.get(p));
						return false;
					}
					return true;
				} else if (p_details[FIELD_TYPE].equalsIgnoreCase(TYPE_FLAG)) {
					return true;
				} else if (p_details[FIELD_TYPE].equalsIgnoreCase(TYPE_FLOAT)) {
					Float.valueOf(input.get(p));
					return true;
				} else if (p_details[FIELD_TYPE].equalsIgnoreCase(TYPE_INT)) {
					Integer.valueOf(input.get(p));
					return true;
				}
			} catch (NumberFormatException nfe) {
				LB.error("Parameter " + p + " expected value of type " + p_details[FIELD_TYPE] + " but recieved " + input.get(p)); 
				LB.die();
			}
		} else {
			LB.error("Unrecognized paramter fetch requested: " + p);
			LB.die();
		}
		return false;
	}
	
	public void parse_input(HashMap<String, String> Variables) {
		if (Variables == null) {
			usage();
		}
		assert (Variables != null);
		
		if (Variables.containsKey(PARAM_HELP[FIELD_NAME])){
			LB.notice("-" + PARAM_HELP[FIELD_NAME] + " flag given.  Displaying help and quitting.");
			usage();
		}
		
		/* This block checks all of the required parameters */
		for (String p : req_parameters) {
			if (Variables.containsKey(p)) {
				String[] p_details = PARAMETERS.get(p); 
				if (p_details[FIELD_VARS].equalsIgnoreCase("n")) {
					CommandLine.test_parameter_count_min(LB, p, Variables.get(p), 1);
				} else {
					CommandLine.test_parameter_count(LB, p, Variables.get(p), Integer.valueOf(p_details[FIELD_VARS]));
				}
				input.put(p, Variables.get(p));
				LB.notice(" * " + p_details[FIELD_DESC]  +  ": " + input.get(p));
			} else {
				LB.notice("Required parameter -" + p + " not found");
				usage();
			}
			Variables.remove(p);
		}
		
		/* This block checks for optional parameters. */
		for (String p : opt_parameters) {
			String[] p_details = PARAMETERS.get(p);
			if (Variables.containsKey(p)) {
				if (p_details[FIELD_TYPE].equals(TYPE_FLAG)) {		//if type = flag, then set to true if false.
					input.put(p, "true");
					Variables.remove(p);
					continue;
				}   
				if (p_details[FIELD_VARS].equalsIgnoreCase("n")) {
					CommandLine.test_parameter_count_min(LB, p, Variables.get(p), 1);
				} else {
					CommandLine.test_parameter_count(LB, p, Variables.get(p), Integer.valueOf(p_details[FIELD_VARS]));
				}
				input.put(p, Variables.get(p));	
			} else {
				LB.debug(p + " does not exists");
				input.put(p, p_details[FIELD_DEFAULT]);
			}
			LB.notice(" * " + p_details[FIELD_DESC]  +  ": " + input.get(p));
			Variables.remove(p);
		}


		/* This block checks for keys that are left over. */
		Iterator<String> keys = Variables.keySet().iterator();
		if (keys.hasNext()) {
			LB.error("Could not process the following flags:");
			for (String k : new IterableIterator<String>(keys)) {
				LB.error("  * " + k);
			}
			LB.die();
		}
		
		/* This block makes sure all keys are valid for type expected valid */
		Iterator<String> input_keys = input.keySet().iterator();
		for (String k : new IterableIterator<String>(input_keys)) {
			test(k);
		}		

	}

	public String get(String p) {
		if (input.get(p) == null) {
			return null;
		}
		return input.get(p);
	}
	
	public Boolean get_flag(String p) {
		if ( !PARAMETERS.get(p)[FIELD_TYPE].equalsIgnoreCase(TYPE_FLAG)) {
			LB.error("ParseInput.get_flag() called on parameter -" + p + " but it is type: " + PARAMETERS.get(p)[FIELD_TYPE]);
			LB.die();
		}
		if (input.get(p).equals("true")) {
			return true;
		} else if (input.get(p).equals("false")) {
			return false;
		} else {
			LB.error("Value \"" + input.get(p) +"\" found for boolean.  Error in get_flag()");
			LB.die();
		}
		return false;
	}
	
	
}
