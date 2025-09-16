package src.projects.MutationAnalysis;

import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Time;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.libs.IndelsInRegion;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.VariationDButils;

/**
 * 
 * @author alirezak
 * @version 1.0
 */

public class ExportSomaticIndels{


	/**
	 *  Maps sample names to their corresponding pileup browser.
	 *  If the pileUp index is already built then it just loads it otherwise it builds and stores the index first. 
	 */
	private static int maxNormalLibs = 0;
	private static float maxNormalTumorRatio = (float) 0.5;
	private static int matchingBandWidth = 10;
	private static Log_Buffer LB;
	
	private static PSQLutils psqlu;
	private static String psqlFile;
	private static String outPath;
	private static String databaseName;

	private static String libraryTable = "library";
	private static String sampleTable = "sample";
	private static String sampleInfoFile;
	private static String outFileName;

	private ExportSomaticIndels() {}
	
	/**
	 * 
	 * @param logB
	 * @param psqlFile : postgeres configuration file
	 * @param outPath : cancer indel output file 
	 * @param maxNormalLibs : maximum number of normal libraries in the database that the indel is observed in.
	 * @param matchingBandWidth : bandwidth for matching indels (default is 0, i.e. two indels that overlap are considered matching)
	 */
	
	public static void storeCancerSomaticIndels(Log_Buffer logB, String psqlFile, int maxNormalLibs, 
			int  matchingBandWidth, String outPath) {
		ExportSomaticIndels.LB = logB;
		ExportSomaticIndels.psqlFile = psqlFile;
		ExportSomaticIndels.maxNormalLibs = maxNormalLibs;
		ExportSomaticIndels.matchingBandWidth = matchingBandWidth;  
		ExportSomaticIndels.outPath = outPath;
		storeCancerSomaticIndels();
	}
	
	public static void storeCancerSomaticIndels(){
		long start = System.currentTimeMillis();
		LB.notice("loading indels from database");
		psqlu = new PSQLutils(LB, psqlFile, databaseName);
		IndelsInRegion.setPSQLutils(psqlu);
		Utils.creatDirectory(outPath + "/insertions");
		Utils.creatDirectory(outPath + "/deletions");
		IndelsInRegion.storeCancerExclusiveInsertions(LB, controlLibraries, cancerLibraries, matchingBandWidth, maxNormalLibs, maxNormalTumorRatio, outPath + "/insertions/" + outFileName + ".ins");
		splitByChromosome(outPath + "/insertions/" + outFileName + ".ins");
		IndelsInRegion.storeCancerExclusiveDeletions(LB, controlLibraries, cancerLibraries, matchingBandWidth, maxNormalLibs, maxNormalTumorRatio, outPath + "/deletions/" + outFileName + ".del");
		splitByChromosome(outPath + "/deletions/" + outFileName + ".del");
		LB.notice(" cancer indels loaded from database in " + Time.TimeTaken(start));
	}
	
	private static void splitByChromosome(String file) {
		//20636077        D       1       6306107 6306107 6306108 1       HS2702  1       0       HS2702
		FileIn in = new FileIn (LB, file, "\t", true);
		String [] line;
		String header = "";
		HashMap <String, FileOut > fileMap = new HashMap <String, FileOut > ();
		String path = Utils.getFilePath(file);
		String fname = Utils.getFileName(file);
		while ((line = in.get_next())!=null){
			if (line[0].startsWith("#")){
				header = Utils.stringArrayToString(line, "\t");
				continue;
			}
			String chr = line[2];
			if (!chr.startsWith("chr")){
				chr = "chr" + chr;
			}
			if (!fileMap.containsKey(chr)){
				fileMap.put(chr, new FileOut (LB, path + "/" + chr + "." + fname, false));
				fileMap.get(chr).writeln(header);
			}
			fileMap.get(chr).writeln(Utils.stringArrayToString(line, "\t"));
		}
		
		in.close();
		for (FileOut fo:fileMap.values()){
			fo.close();
		}
	}

	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_MAX_NORMALS [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_MAX_NORM_RAT [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_DB_NAME [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_LIBRARY_INFO_FILE	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_OUT_FILE [ParseInput.FIELD_NAME]);
		}
	};

	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_WINDOW [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_EXACT_MATCHING[ParseInput.FIELD_NAME]);
		}
	};
	private static HashSet<String> cancerLibraries;
	private static HashSet<String> controlLibraries;
	private static Boolean exactMatching;


	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psqlFile 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		outPath	= 					pi.get(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]); 
		maxNormalLibs = Integer.valueOf(pi.get(ParseInput.PARAM_MAX_NORMALS[ParseInput.FIELD_NAME]));
		maxNormalTumorRatio = Float.valueOf(pi.get(ParseInput.PARAM_MAX_NORM_RAT[ParseInput.FIELD_NAME]));
		databaseName	= 		pi.get(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
		exactMatching = Boolean.valueOf(pi.get(ParseInput.PARAM_EXACT_MATCHING		[ParseInput.FIELD_NAME]));
		matchingBandWidth = Integer.valueOf(pi.get(ParseInput.PARAM_WINDOW[ParseInput.FIELD_NAME]));
		if (exactMatching){
			matchingBandWidth = -1;
		}
		sampleInfoFile = pi.get(ParseInput.PARAM_LIBRARY_INFO_FILE	[ParseInput.FIELD_NAME]);
		outFileName = pi.get(ParseInput.PARAM_OUT_FILE[ParseInput.FIELD_NAME]);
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
		LB.debug("cancer libraries " + Utils.stringArrayToString(cancerLibraries, ","));
		LB.debug("control libraries " + Utils.stringArrayToString(controlLibraries, ","));
		in.close();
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
		LB.Version("Finding Somatic Indels", "$Revision: 1.0 $");
		HashMap<String, String> Variables = null;
		try {
			Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		parse_input(Variables);										//interprets command line args.
		assert(Variables != null);
		psqlu = new PSQLutils(LB, psqlFile, databaseName);
		VariationDButils.init(LB, psqlu);
		init();
		storeCancerSomaticIndels();
		psqlu.close();
		LB.notice("done");
		LB.close();
	}
}
