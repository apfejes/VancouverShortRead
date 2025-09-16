package src.projects.MutationAnalysis;


import java.util.ArrayList;
import java.util.HashMap;


import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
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
import src.projects.VariationDatabase.objects.EnsemblMaps;
import src.projects.VariationDatabase.objects.SNP_TYPE;


/**
 * 
 * @author alirezak
 * @version 1.0
 */

public class ExportSomaticSNPsForLibrarySet{


	private static final String CANCER_SNP_DIRECTORY_NAME = "cancer_libraries";
	private static final String CONTROL_SNP_DIRECTORY_NAME ="control_libraries";
	private static final String CHR_PREFIX_NAME = "chr";
	private static final boolean DEBUG = false;
	
	/**
	 *  Maps sample names to their corresponding pileup browser.
	 *  If the pileUp index is already built then it just loads it otherwise it builds and stores the index first. 
	 */
	private static int maxNormalLibs = 0;
	private static Log_Buffer LB;
	
	private static PSQLutils psqlu;
	private static String psqlFile;
	private static String confFile;
	private static String outPath;
	private static String snpOutputFile;
	private static int minSnpObs;
	private static float minSnpObsPercent;
	
	private static EnsemblMaps ensemblMap;
	
	private ExportSomaticSNPsForLibrarySet() {}
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_FILE	[ParseInput.FIELD_NAME]);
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
		confFile =  					pi.get(ParseInput.PARAM_CONF 	[ParseInput.FIELD_NAME]);
		outPath	= 					pi.get(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]); 
		minSnpObs = Integer.valueOf(pi.get(ParseInput.PARAM_MINOBS[ParseInput.FIELD_NAME]));
		minSnpObsPercent = Float.valueOf(pi.get(ParseInput.PARAM_MINPERCENT[ParseInput.FIELD_NAME]));
		maxNormalLibs = Integer.valueOf(pi.get(ParseInput.PARAM_MAX_NORMALS[ParseInput.FIELD_NAME]));
		snpOutputFile = pi.get(ParseInput.PARAM_OUT_FILE [ParseInput.FIELD_NAME]);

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
		ExportSomaticSNPsForLibrarySet.LB = logB;
		ExportSomaticSNPsForLibrarySet.psqlFile = psqlFile;
		ExportSomaticSNPsForLibrarySet.maxNormalLibs = maxNormalLibs;
		ExportSomaticSNPsForLibrarySet.outPath = outPath;
		ExportSomaticSNPsForLibrarySet.minSnpObs = minSnpObs;
		ExportSomaticSNPsForLibrarySet.minSnpObsPercent = minSnpObsPercent;
		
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
		long st = System.currentTimeMillis();

		LB.debug("loading the control snp counts");
		HashMap <Integer, Integer> controlSNP_Count = loadControlSNP_Count(outPath+"/"+CONTROL_SNP_DIRECTORY_NAME,
				minSnpObs, minSnpObsPercent);
		LB.debug("The control snp counts loaded in " + Time.TimeTaken(st));
		FileOut somaticSnpsFile = new FileOut (LB, outPath+"/"+snpOutputFile, false);

		somaticSnpsFile.writeln("#\tsnp_id\tchromosome\tposition\tvariation_obs\tcanonical_obs\tvariation_obs_count" +
						"\tcanonical_obs_count\tcoverage\tcancer_count\tnormal_count\tlib_name");

		int totalCount = 0;
		int totalDbsnpFiltered = 0, totalRnaFiltered = 0;
		for (String file:Utils.getFilesInDir(outPath+"/"+CANCER_SNP_DIRECTORY_NAME)){
			long t = System.currentTimeMillis();
			int dbsnpFiltered = 0, rnaFiltered=0;
			FileIn in = new FileIn (LB, outPath+"/"+CANCER_SNP_DIRECTORY_NAME+"/"+file, "\t", true);
			String [] line = null;
			
			String libName = "";
			if (file.indexOf('.') < 0){
				libName = file;
			} else {
				libName = file.substring(0, file.indexOf('.'));
			}
			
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
					
					if (SNPsInRegion.isRNAeditBySNPid(snpId)){
						rnaFiltered ++;
					}
					else 
					if (SNPsInRegion.isInDBSNPbySNPid(snpId, "129")){
						dbsnpFiltered ++;
					} else {
					
						SNP snp = SNPsInRegion.getSNPInfoById(snpId);
						if (snp != null) {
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
						}
						count ++;
					} 					
				}

			}
			LB.debug(count + " somatic snps found in " + libName  + " in " + Time.TimeTaken(t));
			LB.notice(dbsnpFiltered+ " snps fitlered agains dbsnp 129");
			LB.notice(rnaFiltered+ " snps fitlered agains RNA Edits");
			totalDbsnpFiltered  += dbsnpFiltered;
			totalRnaFiltered += rnaFiltered;
			totalCount += count;
			in.close();
			//break;
		}
		somaticSnpsFile.close();
		LB.notice(totalCount + " somatic snps computed in " + Time.TimeTaken(start));
		LB.notice(totalDbsnpFiltered+ " snps fitlered agains dbsnp 129");
		LB.notice(totalRnaFiltered+ " snps fitlered agains RNA Edits");


	}
	

	public static void importSomaticSNPsAndCollapse(){

		Utils.creatDirectory(outPath+"/"+snpOutputFile);
		FileOut report = new FileOut (LB, outPath+"/"+snpOutputFile+"/report.txt", false);
		
		long start = System.currentTimeMillis();
		long begin = start;
		if (!Utils.fileExists(outPath+"/"+CANCER_SNP_DIRECTORY_NAME)){
			LB.notice("importing cancer snps ids");
			importCancerSNP_ids(outPath+"/"+CANCER_SNP_DIRECTORY_NAME);
			LB.notice("cancer snps ids imported in " + Time.TimeTaken(start));
			report.writeln("cancer snps ids imported in " + Time.TimeTaken(start));
			start = System.currentTimeMillis();
		} else {
			LB.notice("using previously imported cancer snps ids");
			report.writeln("using previously imported cancer snps ids");
		}

		if (!Utils.fileExists(outPath+"/"+CONTROL_SNP_DIRECTORY_NAME)){
			LB.notice("importing control snps ids");
			importControlSNP_ids(outPath+"/"+CONTROL_SNP_DIRECTORY_NAME);
			LB.notice("control snps ids imported in " + Time.TimeTaken(start));
			report.writeln("control snps ids imported in " + Time.TimeTaken(start));
		} else {
			LB.notice("using previously imported control snps ids");
			report.writeln("using previously imported control snps ids");
		}
		long st = System.currentTimeMillis();

		LB.debug("loading the control snp counts");
		HashMap <Integer, Integer> controlSNP_Count = loadControlSNP_Count(outPath+"/"+CONTROL_SNP_DIRECTORY_NAME,
				minSnpObs, minSnpObsPercent);
		LB.debug("The control snp counts loaded in " + Time.TimeTaken(st));

		
		HashMap <Integer, String> snpIdLibsMap = new HashMap <Integer, String> (); 
		int libCount = 0;
		long t = System.currentTimeMillis();
		for (String file:Utils.getFilesInDir(outPath+"/"+CANCER_SNP_DIRECTORY_NAME)){
			FileIn in = new FileIn (LB, outPath+"/"+CANCER_SNP_DIRECTORY_NAME+"/"+file, "\t", true);
			String [] line = null;
			
			String libName = "";
			if (file.indexOf('.') < 0){
				libName = file;
			} else {
				libName = file.substring(0, file.indexOf('.'));
			}
			libCount ++;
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
				if (!controlSNP_Count.containsKey(snpId)){
					add = true;
				} else {
					if (controlSNP_Count.get(snpId) <= maxNormalLibs){
						add = true;
					}
				}
				if (add){
					if (!snpIdLibsMap.containsKey(snpId)){
						snpIdLibsMap.put(snpId, libName);
					} else {
						snpIdLibsMap.put(snpId, snpIdLibsMap.get(snpId)+","+libName);
					}
					count ++;					
				}
				if(DEBUG){
					// ESCA-JAVA0076:
					if (count > 10){
						break;
					}	
				}
			}
			in.close();
			if(DEBUG){
				if (libCount > 10){
					break;
				}
			}
		}

		int dbsnpFiltered = 0, rnaFiltered=0;
		LB.debug(snpIdLibsMap.size() + " unique snps found in " + libCount + " libraries in " + Time.TimeTaken(t));
		report.writeln(snpIdLibsMap.size() + " unique snps found in " + libCount + " libraries in " + Time.TimeTaken(t));
		t = System.currentTimeMillis();

		int c = 0;
		int nonCodingCount = 0;
		int CodingCount = 0;
		int synCount = 0;
		int nonSynCount = 0;

		FileOut somaticSnpsFile = new FileOut (LB, outPath+"/"+snpOutputFile + "/" + snpOutputFile , false);
		somaticSnpsFile.writeln("#"+SNP.header()+ "\tlibIds\tlibCount\tsynFlag");

		int highControlFiltered = 0;
		for (int snpId:snpIdLibsMap.keySet()){
			if (++c % 100000 == 0){
				LB.debug("processed " + c + "/" + snpIdLibsMap.size());
				somaticSnpsFile.flush();
				//break;
			}
			int cancerCount = snpIdLibsMap.get(snpId).split(",").length;
			int normalCount = 0;
			if (controlSNP_Count.containsKey(snpId)){
				normalCount = controlSNP_Count.get(snpId);
			}

			//filtering snps that occur in more than half of the times they occur in cancer libraries as in control samples.
			if ( normalCount >  cancerCount/2){
				highControlFiltered ++;
			} else if (SNPsInRegion.isInDBSNPbySNPid(snpId, "129")){
				dbsnpFiltered ++;
			} else if (SNPsInRegion.isRNAeditBySNPid(snpId)) {
				rnaFiltered ++;
			} else {
				SNP snp = SNPsInRegion.getSNPInfoById(snpId);
				if (snp != null && Ensembl.isValidChromosome(snp.get_chromosome())) {
					String synFlag = "unknown";
					
					SNP_TYPE snpType = SNPsInRegion.getSNPType(LB, snp, ensemblMap);
					if (snpType == SNP_TYPE.CODING){
						CodingCount ++;
						synFlag = "cd";
					}
					if (snpType == SNP_TYPE.NON_CODING){
						nonCodingCount ++;
						synFlag = "nc";
					}
					if (snpType == SNP_TYPE.SYNOUNYMOUS){
						synCount++;
						synFlag = "syn";
					}
					if (snpType == SNP_TYPE.NON_SYNOUNYMOUS){
						nonSynCount ++;
						synFlag = "nsyn";
					}
					if (snpType == SNP_TYPE.NON_SENSE){
						synFlag = "nsen";
					}
					
					snp.set_normal_count(normalCount);
					snp.set_cancer_count(cancerCount);
					somaticSnpsFile.writeln(snp.toString()+ "\t"+
							snpIdLibsMap.get(snpId) + "\t" + cancerCount + "\t" + synFlag);
				}
			} 					

		}
		
		LB.debug("filtering and taging done in " + Time.TimeTaken(t));
		report.writeln("filtering and taging done in " + Time.TimeTaken(t));
		LB.notice(dbsnpFiltered+ " snps fitlered agains dbsnp 129");
		LB.notice(rnaFiltered+ " snps fitlered agains RNA Edits");
		LB.notice(highControlFiltered+ " snps fitlered since they occur in high number of normals");
		report.writeln(dbsnpFiltered+ " snps fitlered agains dbsnp 129");
		report.writeln(rnaFiltered+ " snps fitlered agains RNA Edits");
		report.writeln(highControlFiltered+ " snps fitlered since they occur in high number of normals");
		somaticSnpsFile.close();
		report.writeln("whole process finished in " + Time.TimeTaken(begin));
		report.close();
		splitByChromosome(outPath+"/"+snpOutputFile + "/" + snpOutputFile, outPath + "/" + snpOutputFile, snpOutputFile);
	}

	private static void splitByChromosome(String inputPath, String outPath, String outName) {
		Long start = System.currentTimeMillis();
		LB.debug("spliting snps across separate files for each chromosome " + inputPath);
		FileIn in = new FileIn(LB, inputPath, "\t", true);
		int c = 0;
		String [] line = null;
		HashMap <String, FileOut> fmap = new HashMap <String, FileOut> ();
		/**
		 * #       snp_id  chromosome      position        variation_obs   canonical_obs   variation_obs_count    
		 *  canonical_obs_count     coverage        cancer_count    normal_count    lib_name lib_count tsynFlag
		 *  
		 * 115578411       4       59658750        C       T       16      15      31      2       2       A01417, HS8799	2	nc
		 * 
		 */
		String header = null;
		while ((line = in.get_next()) != null) {
			if (line[0].startsWith("#")){
				header = Utils.stringArrayToString(line, "\t");
				continue;
			}
			// ESCA-JAVA0076:
			if (++c % 1000000 == 0) {
				LB.debug("Processed " + c + " snps ");
			}

			if (line[1].toLowerCase().equals("mt")) {
				line[1] = "M";
			}

			if (!fmap.containsKey(line[1]) ){
				//new chromosome need to start a new file
				FileOut out = new FileOut (LB, outPath+"/"+CHR_PREFIX_NAME+line[1]+"."+outName, false);
				if (header != null){
					out.writeln(header);
				}
				fmap.put(line[1], out);
			}
			String s=null;
			for(String t:line){
				if (s == null) {
					s = t;
				} else {
					s += "\t" + t;
				}
			}
			fmap.get(line[1]).writeln(s);
		}
		for (String s:fmap.keySet()){
			fmap.get(s).close();
		}
		LB.debug("spliting done in " + Time.TimeTaken(start));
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
			if(DEBUG){
				break;				
			}

		}
		return res;
	}


	private static void importCancerSNP_ids(String path) {
		Utils.creatDirectory(path);
		SNPsInRegion.storeCancerControlSNP_IdsByLibrary(path, null, 0, 0, true );		
	}

	private static void importControlSNP_ids(String path) {
		Utils.creatDirectory(path);
		SNPsInRegion.storeCancerControlSNP_IdsByLibrary(path, null, 0, 0, false);		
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
		Ensembl ens = Ensembl.init(LB, "human", confFile, "A");	// build the Ensembl interface
		ensemblMap  = new EnsemblMaps(LB, ens);
		psqlu = new PSQLutils(LB, psqlFile, "SNP_Database_hg18");
		SNPsInRegion.Init(LB, psqlu, ens, psqlFile, false);
		importSomaticSNPsAndCollapse();
		psqlu.close();
		LB.notice("done");
		LB.die();
	}
}
