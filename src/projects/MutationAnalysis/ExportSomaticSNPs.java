package src.projects.MutationAnalysis;


import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;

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
 * export somatic SNPS (i.e. SNPs that exclusively occur in the cancer samples and not the normals). 
 * It first dump the snp_id's of all the samples (a file for each sample) then finds the snp_id's that occur only in tumor samples.
 * Then given the snp_id's of the cancer exclusive SNP's it extracts the information for each snp from the database.
 * 
 * @author alirezak
 * @version 1.0
 */

public class ExportSomaticSNPs{


	private static final String CANCER_SNP_DIRECTORY_NAME = "cancer_libraries";
	private static final String CONTROL_SNP_DIRECTORY_NAME ="control_libraries";
	private static final String CHR_PREFIX_NAME = "chr";
	private static final boolean DEBUG = false;
	private static String libraryTable = "library";
	private static String sampleTable = "sample";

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
	private static int minSnpObs; //minimum number of reads mapped to the variation allele
	private static float minSnpObsPercent; //minimum percentage of the reads mapped to the variation allele
	private static String database;
	private static String dbsnpVer;
	private static String sampleInfoFile;
	private static boolean getSNP_Types;
	private static EnsemblMaps ensemblMap;

	private ExportSomaticSNPs() {}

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
			add(ParseInput.PARAM_MAX_NORM_RAT [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_DB_NAME [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_LIBRARY_INFO_FILE	[ParseInput.FIELD_NAME]);
		}
	};

	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_DBSNP_VER	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_SKIP_SNP_TYPES [ParseInput.FIELD_NAME]);
		}
	};
	private static HashSet<String> cancerLibraries;
	private static HashSet<String> controlLibraries;
	private static float maxNormalRatio;



	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psqlFile 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		confFile =  					pi.get(ParseInput.PARAM_CONF 	[ParseInput.FIELD_NAME]);
		outPath	= 					pi.get(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]); 
		minSnpObs = Integer.valueOf(pi.get(ParseInput.PARAM_MINOBS[ParseInput.FIELD_NAME]));
		minSnpObsPercent = Float.valueOf(pi.get(ParseInput.PARAM_MINPERCENT[ParseInput.FIELD_NAME]));
		maxNormalLibs = Integer.valueOf(pi.get(ParseInput.PARAM_MAX_NORMALS[ParseInput.FIELD_NAME]));
		maxNormalRatio = Float.valueOf(pi.get(ParseInput.PARAM_MAX_NORM_RAT[ParseInput.FIELD_NAME]));
		snpOutputFile = pi.get(ParseInput.PARAM_OUT_FILE [ParseInput.FIELD_NAME]);		
		database = pi.get(ParseInput.PARAM_DB_NAME [ParseInput.FIELD_NAME]);
		dbsnpVer = pi.get(ParseInput.PARAM_DBSNP_VER[ParseInput.FIELD_NAME]);
		if (!Variables.containsKey(ParseInput.PARAM_DBSNP_VER)){
			dbsnpVer = null;
		}
		sampleInfoFile =  pi.get(ParseInput.PARAM_LIBRARY_INFO_FILE[ParseInput.FIELD_NAME]);
		getSNP_Types = !Boolean.valueOf(pi.get(ParseInput.PARAM_SKIP_SNP_TYPES[ParseInput.FIELD_NAME]));
	}


	@SuppressWarnings("unused")
	private static void exportSomaticSNPsOnline(){
		//select o1.snp_id, o1.library_id from observations as o1 where (select count(o2.snp_id) from observations as o2, library as l where o1.snp_id = o2.snp_id and o2.library_id = l.library_id and l.cancer = false) = 0 limit 10;
		Utils.creatDirectory(outPath+"/"+snpOutputFile);
		FileOut report = new FileOut (LB, outPath+"/"+snpOutputFile+".report.txt", false);

		long start = System.currentTimeMillis();
		long begin = start;
		HashMap <Integer, String> librayIdNameMap = new HashMap <Integer, String> ();
		HashMap <String, Boolean> librayNameCancerMap = new HashMap <String, Boolean> ();

		String q = "select name, library_id, cancer from library";
		ResultSet rs = psqlu.select_statement(q);
		String controlIds = "";

		while (PSQLutils.do_next(rs)){
			// ESCA-JAVA0076:

			int libId = PSQLutils.get_field_Integer(rs, "library_id");
			librayIdNameMap.put(libId, PSQLutils.get_field_String(rs, "name"));
			librayNameCancerMap.put(PSQLutils.get_field_String(rs, "name"), PSQLutils.get_field_Boolean(rs, "cancer"));
			if (!PSQLutils.get_field_Boolean(rs, "cancer")){
				if (controlIds.length() == 0){
					controlIds = "" + libId;
				} else {
					controlIds += "," + libId;
				}
			}
		}
		PSQLutils.close_resultset(rs);


		q = "select s.snp_id from snp as s where " +
		"(select count(o.snp_id) from observations as o where s.snp_id = o.snp_id and o.library_id in ("
		+ controlIds + ") limit " + (maxNormalLibs + 1) + " ) <= " + maxNormalLibs;

		if (DEBUG){
			q += " limit 32";
		}

		rs = psqlu.select_statement_large_query(q);
		HashMap <Integer, String> snpIdLibsMap = new HashMap <Integer, String> ();
		int c = 0;
		while (PSQLutils.do_next(rs)){
			if (++c % 1000 == 0){
				LB.debug("found " + c + " somatic snvs");
			}

			int snpId = PSQLutils.get_field_Integer(rs, "snp_id");
			for (int libraryId: SNPsInRegion.getLibIdsWithSNV(snpId)){
				if (!snpIdLibsMap.containsKey(snpId)){
					snpIdLibsMap.put(snpId, librayIdNameMap.get(libraryId));
				} else {
					snpIdLibsMap.put(snpId, snpIdLibsMap.get(snpId)+","+librayIdNameMap.get(libraryId));
				}
			}
		}
		PSQLutils.close_resultset(rs);

		LB.debug(snpIdLibsMap.size() + " somatic snp ids found in " + Time.TimeTaken(start));
		start = System.currentTimeMillis();

		report.writeln(snpIdLibsMap.size() + " somatic snp ids found in " + Time.TimeTaken(start));
		FileOut somaticSnpsFile = new FileOut (LB, outPath+"/"+snpOutputFile + "/" + snpOutputFile , false);
		somaticSnpsFile.writeln("#"+SNP.header()+ "\tlibIds\tlibCount\tsynFlag");

		int highControlFiltered = 0;
		c = 0;
		int dbsnpFiltered = 0;
		int rnaFiltered = 0;
		int CodingCount = 0;
		int nonCodingCount = 0;
		int synCount = 0;
		int nonSynCount = 0;
		for (int snpId:snpIdLibsMap.keySet()){
			// ESCA-JAVA0076:
			if (++c % 100000 == 0){
				LB.debug("processed " + c + "/" + snpIdLibsMap.size());
				somaticSnpsFile.flush();
				//break;
			}
			int cancerCount = 0;
			int normalCount = 0;		
			String cancerLibs = "";
			for ( String l:snpIdLibsMap.get(snpId).split(",")){
				if (librayNameCancerMap.get(l)){
					if (cancerLibs.length() == 0){
						cancerLibs = l;
					} else {
						cancerLibs += "," + l;
					}
					cancerCount ++;
				} else {
					normalCount ++;
				}
			}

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
					SNP_TYPE snpType = SNP_TYPE.UNKNOWN;
					if (getSNP_Types){
						snpType = SNPsInRegion.getSNPType(LB, snp, ensemblMap);
					}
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
							cancerLibs + "\t" + cancerCount + "\t" + synFlag);
				}
			} 					

		}

		LB.debug("filtering and taging done in " + Time.TimeTaken(start));
		report.writeln("filtering and taging done in " + Time.TimeTaken(start));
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



	private static void exportSomaticSNPsOffline(){

		Utils.creatDirectory(outPath+"/"+snpOutputFile);
		FileOut report = new FileOut (LB, outPath+"/"+snpOutputFile+".report.txt", false);

		long start = System.currentTimeMillis();
		long begin = start;
		LB.notice("exporting cancer snps ids");
		exportCancerSNP_ids(outPath+"/"+CANCER_SNP_DIRECTORY_NAME);
		LB.notice("cancer snps ids exported in " + Time.TimeTaken(start));
		report.writeln("cancer snps ids exported in " + Time.TimeTaken(start));
		start = System.currentTimeMillis();

		LB.notice("exporting control snps ids");
		exportControlSNP_ids(outPath+"/"+CONTROL_SNP_DIRECTORY_NAME);
		LB.notice("control snps ids exported in " + Time.TimeTaken(start));
		report.writeln("control snps ids exported in " + Time.TimeTaken(start));
		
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
				// ESCA-JAVA0076:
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
			if ( normalCount / (float) cancerCount >  maxNormalRatio){
				highControlFiltered ++;
			} else if (dbsnpVer != null && SNPsInRegion.isInDBSNPbySNPid(snpId, dbsnpVer)){
				dbsnpFiltered ++;
			} else if (SNPsInRegion.isRNAeditBySNPid(snpId)) {
				rnaFiltered ++;
			} else {
				SNP snp = SNPsInRegion.getSNPInfoById(snpId);
				if (snp != null && Ensembl.isValidChromosome(snp.get_chromosome())) {
					String synFlag = "unknown";
					SNP_TYPE snpType = SNP_TYPE.UNKNOWN;
					if (getSNP_Types){
						snpType = SNPsInRegion.getSNPType(LB, snp, ensemblMap);
					}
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


	private static void exportCancerSNP_ids(String path) {
		Utils.creatDirectory(path);
		SNPsInRegion.storeCancerControlSNP_IdsByLibrary(path, cancerLibraries, minSnpObs, minSnpObsPercent, true );		
	}

	private static void exportControlSNP_ids(String path) {
		Utils.creatDirectory(path);
		SNPsInRegion.storeCancerControlSNP_IdsByLibrary(path, controlLibraries, minSnpObs, minSnpObsPercent, false);		
	}

	private static void loadTargetSamplesFromFile(String fileName){
		cancerLibraries = new HashSet <String> ();
		controlLibraries = new HashSet <String> ();
		FileIn in = new FileIn (LB, fileName, "\t", false);

		String [] line = null;

		while ((line = in.get_next()) != null){
			//tag(ids/type)	group_name   cancer/normal	lib1,lib2,...(type1,type2,...)

			if (line[0].startsWith("#")){
				continue;
			}
			if (line.length < 4){
				LB.error("expecting three fields in each line in sample file names");
				LB.die();
			}
			if (line[0].equals("ids")){
				for (String l:line[3].split(",")){
					if (line[2].toLowerCase().equals("cancer") || line[2].toLowerCase().equals("tumor")){
						cancerLibraries.add(l);
					} else if (line[2].toLowerCase().equals("normal") || line[2].toLowerCase().equals("control")){
						controlLibraries.add(l);
					} else {
						LB.error("expecting cancer/normal as sample type in " + fileName);
						LB.die();
					}
				}
			} else if (line[0].equals("type")){
				//type => tissue:type:sub_type:location:protocol eg. blood:lymphoma:dlbcl:lymph:genome
				HashSet <String> libNames = getLibrariesByType (line[2].toLowerCase().equals("cancer") || line[2].toLowerCase().equals("tumor"), line[3]);
				if (line[2].toLowerCase().equals("cancer") || line[2].toLowerCase().equals("tumor")){
					cancerLibraries.addAll(libNames);
				} else {
					controlLibraries.addAll(libNames);
				}
			} else {
				LB.error("expecting ids or type in the first field in sample file names");
				LB.die();
			}
		}
		LB.debug("cancer libs: " + Utils.stringArrayToString(cancerLibraries, ",") );
		LB.debug("control libs: " + Utils.stringArrayToString(controlLibraries, ",") );
		in.close();
	}


	private static HashSet<String> getLibrariesByType(boolean cancer, String typeStr) {

		String [] ss = typeStr.split(":", -1);
		//tissue:type:sub_type:location:protocol eg. blood:lymphoma:dlbcl:lymph:genome
		String tissue = ss[0];
		String type = ss[1];
		String subType = ss[2];
		String location = ss[3];
		String protocol = ss[4];

		HashSet <String> targetLibs = new HashSet <String> ();
		String q = "SELECT name FROM " + libraryTable + " as l, "  + sampleTable +  
			" as s WHERE l.cancer=" + cancer + " AND l.sample_id = s.sample_id";
		boolean typeSepcified = false;
		if (tissue.length() != 0 ){
			q += " AND tissue = '" + tissue + "'";
			typeSepcified = true;
		}
		if (type.length() != 0 ){
			q += " AND type = '" + type + "'";
			typeSepcified = true;
		}
		if (subType.length() != 0 ){
			q += " AND sub_type = '" + subType + "'";
			typeSepcified = true;
		}
		if (location.length() != 0 ){
			q += " AND location = '" + location + "'";
			typeSepcified = true;
		}
		if (!typeSepcified){
			q = "SELECT name FROM " + libraryTable + " as l WHERE l.cancer=" + cancer;
		}
		if (protocol != null && protocol.length() != 0){
			q += " AND l.protocol  = '"+ protocol +"'";
		} 

		ResultSet rs = psqlu.select_statement(q);
		while (PSQLutils.do_next(rs)){
			String lib = PSQLutils.get_field_String(rs, "name");
			targetLibs.add(lib);
		}
		PSQLutils.close_resultset(rs);
		return targetLibs;
	}

	private static void init(){
		loadTargetSamplesFromFile(sampleInfoFile);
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
		psqlu = new PSQLutils(LB, psqlFile, database);
		SNPsInRegion.Init(LB, psqlu, ens, psqlFile, false);
		init();
		exportSomaticSNPsOffline();
		//exportSomaticSNPsOnline();
		psqlu.close();
		LB.notice("done");
		LB.die();
	}
}
