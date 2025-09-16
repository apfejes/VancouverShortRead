package src.projects.MutationAnalysis;


import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.HashMap;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Time;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.SNPsInRegion;



/**
 * 
 * @author alirezak
 * @version 1.0
 */

public class ExportSomaticSNPsParallel{


	private static final String CANCER_SNP_DIRECTORY_NAME = "cancer_libraries";
	private static final String CONTROL_SNP_DIRECTORY_NAME ="control_libraries";
	private static final String SOMATIC_SNP_FILE_NAME = "somatic_snps.txt";
	private static final int THREAD_NUM = 64;

	/**
	 *  Maps sample names to their corresponding pileup browser.
	 *  If the pileUp index is already built then it just loads it otherwise it builds and stores the index first. 
	 */
	private static int maxNormalLibs = 0;
	private static Log_Buffer LB;
	
	private static PSQLutils psqlu;
	private static String psqlFile;
	private static String outPath;
	private static int minSnpObs;
	private static float minSnpObsPercent;
	private ExportSomaticSNPsParallel() {}
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINOBS [ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINPERCENT [ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MAX_NORMALS [ParseInput.FIELD_NAME]);


	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{		
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psqlFile 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		outPath	= 					pi.get(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]); 
		minSnpObs = Integer.valueOf(pi.get(ParseInput.PARAM_MINOBS[ParseInput.FIELD_NAME]));
		minSnpObsPercent = Float.valueOf(pi.get(ParseInput.PARAM_MINPERCENT[ParseInput.FIELD_NAME]));
		maxNormalLibs = Integer.valueOf(pi.get(ParseInput.PARAM_MAX_NORMALS[ParseInput.FIELD_NAME]));

	}




	/**
	 * 
	 * @param logB
	 * @param psqlFile : postgeres configuration file
	 * @param outPath : cancer snp output path 
	 * @param maxNormalLibs : maximum number of normal libraries in the database that the SNP is observed in.
	 * @param minSnpObs
	 * @param minSnpObsPercent
	 */
	
	public static void importSomaticSNPs(Log_Buffer logB, String psqlFile,	int minSnpObs, 
			float minSnpObsPercent, int maxNormalLibs, String outPath) {
		ExportSomaticSNPsParallel.LB = logB;
		ExportSomaticSNPsParallel.psqlFile = psqlFile;
		ExportSomaticSNPsParallel.maxNormalLibs = maxNormalLibs;
		ExportSomaticSNPsParallel.outPath = outPath;
		ExportSomaticSNPsParallel.minSnpObs = minSnpObs;
		ExportSomaticSNPsParallel.minSnpObsPercent = minSnpObsPercent;
		
		psqlu = new PSQLutils(LB, psqlFile, "SNP_Database");

		importSomaticSNPs();
	}
	

	public static void importSomaticSNPs(){

		long start = System.currentTimeMillis();
		if (!Utils.fileExists(outPath+"/"+CANCER_SNP_DIRECTORY_NAME)){
			LB.notice("importing cancer snps ids");
			importCancerSNP_ids(outPath+"/"+CANCER_SNP_DIRECTORY_NAME);
			LB.notice("cancer snps ids imported in " + Time.TimeTaken(start));
			start = System.currentTimeMillis();
		} else {
			LB.notice("using previously imported cancer snps ids");
		}

		if (!Utils.fileExists(outPath+"/"+CONTROL_SNP_DIRECTORY_NAME)){
			LB.notice("importing control snps ids");
			importControlSNP_ids(outPath+"/"+CONTROL_SNP_DIRECTORY_NAME);
			LB.notice("control snps ids imported in " + Time.TimeTaken(start));
			start = System.currentTimeMillis();
		} else {
			LB.notice("using previously imported control snps ids");
		}
		
		LB.die();
		HashMap <Integer, Integer> controlSNP_Count = loadControlSNP_Count(outPath+"/"+CONTROL_SNP_DIRECTORY_NAME,
				minSnpObs, minSnpObsPercent);
		FileOut somaticSnpsFile = new FileOut (LB, outPath+"/"+SOMATIC_SNP_FILE_NAME, false);

		somaticSnpsFile.writeln("#\tsnp_id\tchromosome\tposition\tvariation_obs\tcanonical_obs\tvariation_obs_count" +
						"\tcanonical_obs_count\tcoverage\tcancer_count\tnormal_count\tlib_name");

		int totalCount = 0;
		for (String file:Utils.getFilesInDir(outPath+"/"+CANCER_SNP_DIRECTORY_NAME)){
			FileIn in = new FileIn (LB, outPath+"/"+CANCER_SNP_DIRECTORY_NAME+"/"+file, "\t", true);
			String [] line = null;
			String libName = file.substring(0, file.indexOf('.'));
			
			/**
			 * format:
			 	#       snp_id  variation_obs   canonical_obs   converage
			 */
			int count = 0;
			while ((line = in.get_next()) != null){
				if (line[0].startsWith("#")){
					// a header
					continue;
				}
				int snpId = Integer.valueOf(line[0]);
				boolean add = false;
				int normalCount = 0;
				if (!controlSNP_Count.containsKey(snpId)){
					add = true;
					normalCount = 0;
				} else {
					if (controlSNP_Count.get(snpId) <= maxNormalLibs){
						add = true;
					}
					normalCount = controlSNP_Count.get(snpId);
				}
				if (add){
					SNP snp = SNPsInRegion.getSNPInfoById(snpId);

					somaticSnpsFile.writeln(snpId+ "\t"+
							snp.get_chromosome() + "\t" +
							snp.get_position() + "\t" + 
							snp.get_new_base() + "\t" + 
							snp.get_snp_cannonical() + "\t" + 
							line[1] + "\t" +
							line[2] + "\t" +
							line[3] + "\t" +
							snp.get_cancer_count() + "\t" + 
							normalCount + "\t" +
							libName);
					count ++;
				}
			}
			LB.debug(count + " somatic snps found in " + libName );
			totalCount += count;
			in.close();
		}
		somaticSnpsFile.close();
		LB.notice(totalCount + " somatic snps computed in " + Time.TimeTaken(start));

	}
	

	private static HashMap<Integer, Integer> loadControlSNP_Count(String path, int minObs, float minObsPercent) {
		
		HashMap<Integer, Integer> res = new HashMap<Integer, Integer>  ();
		for (String file:Utils.getFilesInDir(path)){
			FileIn in = new FileIn (LB, path+"/"+file, "\t", true);
			String [] line = null;
			/**
			 * format:
			 * snp_id	variation_obs	canonical_obs	coverage
			 */
			while ((line = in.get_next()) != null){
				if (line[0].startsWith("#")){
					// a header
					continue;
				}
				int varObs = Integer.valueOf(line[1]);
				int coverage = Integer.valueOf(line[3]);
				if (varObs < minObs || ((float)varObs / coverage) < minObsPercent){
					continue;
				}
				int snpId = Integer.valueOf(line[0]);
				if (res.containsKey(snpId)){
					res.put(snpId, res.get(snpId) + 1);
				} else {
					res.put(snpId, 1);
				}
			}
		}
		return res;
	}


	private static void importCancerSNP_ids(String path) {
		ArrayList <String> libraries = new ArrayList <String> ();
		
		String q = "select name from library where cancer = true";
		ResultSet rs = psqlu.select_statement(q);
		while (PSQLutils.do_next(rs)){
			libraries.add(PSQLutils.get_field_String(rs, "name"));
		}
		Utils.creatDirectory(path);
		ExportSNPidsParallel.importLibrarys(LB, psqlFile, "SNP_Database", libraries, path, THREAD_NUM);	
		
	}

	private static void importControlSNP_ids(String path) {
		ArrayList <String> libraries = new ArrayList <String> ();
		
		String q = "select name from library where cancer = false";
		ResultSet rs = psqlu.select_statement(q);
		while (PSQLutils.do_next(rs)){
			libraries.add(PSQLutils.get_field_String(rs, "name"));
		}
		Utils.creatDirectory(path);
		ExportSNPidsParallel.importLibrarys(LB, psqlFile, "SNP_Database", libraries, path, THREAD_NUM);	
		
	}


	public static void main(String [] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);		
		LB.Version("Finding Somatic SNPs", "$Revision: 1.0 $");
		HashMap<String, String> Variables = null;
		try {
			Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		parse_input(Variables);										//interprets command line args.
		assert(Variables != null);
		psqlu = new PSQLutils(LB, psqlFile, "SNP_Database");
		SNPsInRegion.Init(LB, psqlu, null, psqlFile, false);
		importSomaticSNPs();
		psqlu.close();
		LB.notice("done");
		LB.die();
	}
}
