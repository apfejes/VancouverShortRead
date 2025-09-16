package src.projects.MutationAnalysis;

import java.util.ArrayList;
import java.util.HashMap;
import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.HTMLOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.MutationAnalysis.Utils.AlignmentUtils;
import src.projects.MutationAnalysis.Utils.AnnotationDButils;
import src.projects.MutationAnalysis.objects.Constants;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.VariationDButils;
import src.projects.VariationDatabase.objects.SNP_TYPE;
import src.projects.VariationDatabase.objects.VariationRecord;

/**
 * Receives a set of variations and a cancer type (or a set of libraries) and output the alignments at each of the 
 * input variations in each of the samples of the given cancer type or the sample input
 * @author alirezak
 * @version 1.0
 * 
 * time java_cur -cp .:/home/alirezak/workspace/Vancouver_Package/classes/:../lib/mysql-connector-java-5.1.6-bin.jar:../lib/sam-1.43.jar:../lib/ensj-39.2.jar:../lib/postgresql-8.4-701.jdbc4.jar projects/SomaticFinder/AlignmentsAtVariationsInCancerSamples -psql /home/alirezak/workspace/Vancouver_Package/lib/PSQL.conf -conf /home/alirezak/workspace/Vancouver_Package/lib/constants_hg18.conf -out_path /projects/alirezak_prj/somatic_mutations/compiled.Jan.05.2012/all.variations/snps/analysis/clustering/by_type/lymphoma/alignments/GENES/LAMA5/ -input_file /projects/alirezak_prj/somatic_mutations/compiled.Jan.05.2012/all.variations/snps/analysis/clustering/by_type/lymphoma/alignments/GENES/LAMA5/lama5.vars -cancer_type dlbcl -protocol Genom
 */

public class ValidateVariations {
	private static Log_Buffer LB;
	private static String confFile;
	private static String psqlFile;
	private static String dbName;
	private static String outputPath;
	private static String variationFile;
	private static ArrayList<VariationRecord> variations;
	private static String libraryInfoFile;
	private static String genomePath; //path to the genome sequence files.
	private static int minBaseQuality; //minimum base quality for a read to be considered.
	private static int minMappingQuality; //minimum mapping quality for a read to be considered.
	/**
	 * Mapping library names to its bam browser. 
	 * For 1000genome libraries a key is made of libname_chromosome (eg. NA9830_chr1) 
	 */
	//private static HashMap <String, BAMBrowser> browserMap;
	private ValidateVariations(){}

	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_CONF 		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_GENOME_PATH [ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MIN_BASE_QUAL[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MIN_MAP_QUAL	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_IN_FILE	[ParseInput.FIELD_NAME]); //variation file		
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_LIBRARY_INFO_FILE [ParseInput.FIELD_NAME]); //library file
		add(ParseInput.PARAM_PSQL[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME[ParseInput.FIELD_NAME]);
	}};
	private static Integer regionStart;
	private static Integer regionEnd;
	private static boolean initialized = false;

	
	
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		confFile 	= 					pi.get(ParseInput.PARAM_CONF [ParseInput.FIELD_NAME]);
		outputPath	= 					pi.get(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]); 
		variationFile 	= 					pi.get(ParseInput.PARAM_IN_FILE		[ParseInput.FIELD_NAME]);
		libraryInfoFile 	= 					pi.get(ParseInput.PARAM_LIBRARY_INFO_FILE [ParseInput.FIELD_NAME]);
		genomePath = 					pi.get(ParseInput.PARAM_GENOME_PATH [ParseInput.FIELD_NAME]);
		minBaseQuality = Integer.valueOf(pi.get(ParseInput.PARAM_MIN_BASE_QUAL[ParseInput.FIELD_NAME]));
		minMappingQuality = Integer.valueOf(pi.get(ParseInput.PARAM_MIN_MAP_QUAL[ParseInput.FIELD_NAME]));
		psqlFile = pi.get(ParseInput.PARAM_PSQL[ParseInput.FIELD_NAME]);
		dbName = pi.get(ParseInput.PARAM_DB_NAME[ParseInput.FIELD_NAME]);
		
		if ((psqlFile == null || dbName == null) && libraryInfoFile == null){
			LB.error("you need to specify a way to get the sample information, either through library_info_file or database");
			LB.error("at least one of the options -library_info_file or (-psql and -db_name) needs to be used");
			LB.die();
		}
	}
	
           
	private static void loadVariations(){
		/**
		 * S	chr	position	obs	canonical syn_tag
		 * S       14      105398512       C       T       na      A01415  unknown
		 */
		
		variations = new ArrayList <VariationRecord> ();
		
		FileIn in = new FileIn (LB, variationFile, "", false);
		
		String [] line = null;
		regionEnd = regionStart = -1; //the region containing the snv's
		
		while ((line = in.get_next())!=null){
			line = line[0].split("\t", -1);
			//I       10      17030544        102437488       102437489                       unknown 3       9       A01417  
			//S       10      198270671       102437510       102437510       C       G       nc      1       9       HS2972  
			if (line[0].startsWith("#")){
				continue;
			}
			if (line.length < 2){
				continue;
			}

			if (line.length < VariationRecord.getElementsCount()){
				LB.error("insufficient elements in line, expecting " +   VariationRecord.getElementsCount() + " seeing " + line.length);
				LB.error(Utils.stringArrayToString(line, "\t"));
				LB.die();
			}
			
			int typeIndex = VariationRecord.getIndexType();
			int chrIndex = VariationRecord.getIndexChr();
			int idIndex = VariationRecord.getIndexId();
			int startIndex = VariationRecord.getIndexStart();
			int endIndex = VariationRecord.getIndexEnd();
			int varObsIndex = VariationRecord.getIndexVarObs();
			int refObsIndex = VariationRecord.getIndexRefObs();
			int tagIndex = VariationRecord.getIndexVarType();
			int cancerCountIndex = VariationRecord.getIndexCancer();
			int normalCountIndex = VariationRecord.getIndexNormal();
			int mutatedLibInTargetSetIndex = VariationRecord.getIndexSamples();

			SNP_TYPE synTag = SNP_TYPE.UNKNOWN;
			
			if (line[tagIndex].equals("nc")){
				synTag = SNP_TYPE.NON_CODING;
			} else if (line[tagIndex].equals("syn")){
				synTag = SNP_TYPE.SYNOUNYMOUS;
			} else if (line[tagIndex].equals("nsyn")){
				synTag = SNP_TYPE.NON_SYNOUNYMOUS;
			} else if (line[tagIndex].equals("nsens")){
				synTag = SNP_TYPE.NON_SENSE;
			} else if (line[tagIndex].equals("cdn")){
				synTag = SNP_TYPE.CODING;
			}

			if (regionStart < 0){
				regionEnd = regionStart = Integer.valueOf(line[startIndex]);
				
			} else {
				regionStart = Utils.min2(regionStart, Integer.valueOf(line[startIndex]));
				regionEnd = Utils.max2(regionEnd, Integer.valueOf(line[endIndex]));
			}
			
			String comments = null;
			if(line.length > mutatedLibInTargetSetIndex + 1){
				comments = line[mutatedLibInTargetSetIndex + 1];
			}
			variations.add(new VariationRecord(line[typeIndex].charAt(0), line[chrIndex], Integer.valueOf(line[idIndex]), Integer.valueOf(line[startIndex]), 
					Integer.valueOf(line[endIndex]), line[varObsIndex], line[refObsIndex], line[mutatedLibInTargetSetIndex], synTag, 
					Integer.valueOf(line[cancerCountIndex]), Integer.valueOf(line[normalCountIndex]), comments));
			
		}
		
		LB.debug("read " + variations.size() + " variations in range " + regionStart + "-" + regionEnd);
		in.close();
		
		
	}
	
	public static void runMain(Log_Buffer LB, String confFile, String psqlFile, String dbName, String outputPath, String variationFile, 
			String libraryInfoFile, String	genomePath, int minBaseQuality, int minMappingQuality){
		
		ValidateVariations.LB = LB;
		ValidateVariations.confFile = confFile;
		ValidateVariations.dbName = dbName;
		ValidateVariations.psqlFile = psqlFile;
		ValidateVariations.outputPath = outputPath;
		ValidateVariations.variationFile = variationFile; 
		ValidateVariations.libraryInfoFile = libraryInfoFile;
		ValidateVariations.genomePath = genomePath;
		ValidateVariations.minBaseQuality = minBaseQuality;
		ValidateVariations.minMappingQuality = minMappingQuality;
		
		if (!initialized){
			init();
		}
		if (Utils.fileExists(outputPath + Constants.COMPLETED_FILE_EXTENTION)){
			LB.debug("looks like the report has already been generated " + outputPath + Constants.COMPLETED_FILE_EXTENTION);
			LB.close();
			return;
		}
			//if a library information file exists then no need to connect to the database to get library informations.
		LB.notice("using a library information file");
		AnnotationDButils.init(LB, null);
		VariationDButils.init(LB, null);
		
		loadVariations();
		
		if (variations.size() != 0){
			HTMLOut html = new HTMLOut(LB, outputPath + Constants.HTML_FILE_EXTENTION);
			html.head_no_wrap();
			FileOut summary = new FileOut (LB, outputPath + Constants.SUMMARY_FILE_EXTENTION, false);
			AlignmentUtils.init(LB, null, null);
			//validate the variation only in the samples they occur in
			AlignmentUtils.variationsAlignmentsInMutatedLibraries(html, summary, variations, libraryInfoFile, genomePath, minBaseQuality, minMappingQuality, confFile);
			html.close();
			summary.close();
			FileOut com = new FileOut(LB, outputPath + Constants.COMPLETED_FILE_EXTENTION, false);
			com.close();
		} else {
			LB.error("either no variation is read or the target sample list is empty");
			LB.die();
		}
		LB.close();
	}
	
	public static void init(){
		PSQLutils psqlu = null;
		if (libraryInfoFile == null){
			psqlu = new PSQLutils(LB, psqlFile , dbName);
		}
		AnnotationDButils.init(LB, psqlu);
		VariationDButils.init(LB, psqlu);
		initialized = true;
	}
	
	public static void main(String [] args){

		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);

		if (Utils.fileExists(outputPath + Constants.COMPLETED_FILE_EXTENTION)){
			LB.debug("looks like the report has already been generated " + outputPath + Constants.COMPLETED_FILE_EXTENTION);
			LB.close();
			return;
		}
		loadVariations();
		
		if (variations.size() != 0 ){
			HTMLOut html = new HTMLOut(LB, outputPath + Constants.HTML_FILE_EXTENTION);
			html.head_no_wrap();
			FileOut summary = new FileOut (LB, outputPath + Constants.SUMMARY_FILE_EXTENTION, false);
			AlignmentUtils.init(LB, null, null);
			//validate the variation only in the samples they occur in
			AlignmentUtils.variationsAlignmentsInMutatedLibraries(html, summary, variations, libraryInfoFile, genomePath, minBaseQuality, minMappingQuality, confFile);
			html.close();
			summary.close();
			FileOut com = new FileOut(LB, outputPath + Constants.COMPLETED_FILE_EXTENTION, false);
			com.close();
		} else {
			LB.error("either no variation is read or the target sample list is empty");
			LB.die();
		}
		LB.close();
	}

}
