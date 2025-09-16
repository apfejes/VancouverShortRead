package src.projects.VariationDatabase;

import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;

import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.SNPsInRegion;



// ESCA-JAVA0100:
/**
 * Custom Analysis for post processing.
 * @author afejes
 * @version $Revision: 3614 $
 */
public class customAnalysis4commonSNPs {


	private customAnalysis4commonSNPs() {}

	private static String output_path;

	private static final String SAMPLES_RNA = "samplesrna";
	private static final String NORMALS_RNA = "normalsrna";
	private static final String SAMPLES_DNA = "samplesdna";
	private static final String NORMALS_DNA = "normalsdna";
	private static final String INPUT_DIR = "input_dir";
	private static final String PSQL = "psql";
	private static final String CONF = "conf";
	private static final String DBNAME = "db_name";
	private static final String SAMPLE_DB = "sampledb";
	
	
	private static String psql_file;
	private static String db_name;
	private static String conf_file;
	private static boolean sampledb;
	
	private static String[] samplesRNA = null;
	private static String[] normalsRNA = null;
	private static String[] samplesDNA = null;
	private static String[] normalsDNA = null;
	private static String inputDir = null;



	private static String[] chromosomes = { "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12",
								"13", "14", "15", "16", "17", "18", "19", "20", "21", "22", "X", "Y", "MT"};

//	private static int MIN_COVG = 5;
//	private static float MIN_SNP_RATIO = 0.25f;

	private static Log_Buffer LB = null;

	private static void parse_input(HashMap<String, String> Variables) {
		if (Variables == null) {
			usage();
		}
		assert (Variables != null);

		if (Variables.containsKey("help")) {
			usage();
		}

		if (Variables.containsKey(SAMPLES_RNA)) {
			samplesRNA = Variables.get(SAMPLES_RNA).split(",");
			if (samplesRNA == null || samplesRNA.length == 0) {
				LB.error("-" + SAMPLES_RNA + " flag must be followed by a list of files to process");
				LB.die();
			}
		}

		if (Variables.containsKey(NORMALS_RNA)) {
			normalsRNA = Variables.get(NORMALS_RNA).split(",");
			if (normalsRNA == null || normalsRNA.length == 0) {
				LB.error("-" + NORMALS_RNA+ " flag must be followed by a list of files to process");
				LB.die();
			}
		}

		if (Variables.containsKey(SAMPLES_DNA)) {
			samplesDNA = Variables.get(SAMPLES_DNA).split(",");
			if (samplesDNA == null || samplesDNA.length == 0) {
				LB.error("-" + SAMPLES_DNA + " flag must be followed by a list of files to process");
				LB.die();
			}
		}

		if (Variables.containsKey(NORMALS_DNA)) {
			normalsDNA = Variables.get(NORMALS_DNA).split(",");
			if (normalsDNA == null || normalsDNA.length == 0) {
				LB.error("-" + NORMALS_DNA+ " flag must be followed by a list of files to process");
				LB.die();
			}
		}

		if (Variables.containsKey(INPUT_DIR)) {
			CommandLine.test_parameter_count(LB, INPUT_DIR, Variables.get(INPUT_DIR), 1);
			inputDir = Variables.get(INPUT_DIR);
			if (inputDir == null || inputDir.length() == 0) {
				LB.error("-" + INPUT_DIR + " flag must be followed by a list of files to process");
				LB.die();
			}
		}


		if (Variables.containsKey("output")) {
			CommandLine.test_parameter_count(LB, "output", Variables.get("output"), 1);
			output_path = Variables.get("output");
			if (!output_path.endsWith(System.getProperty("file.separator"))) {
				output_path = output_path.concat(System.getProperty("file.separator"));
			}
//			LB.notice("Log File: " + output_path + name  + ".log");
//			LB.addLogFile(output_path + name  + ".log");
		} else {
			LB.error("An output directory must be supplied with the -output flag" );
			usage();
		}
		LB.notice(" * Output directory  : " + output_path);
		
		if (Variables.containsKey(PSQL)) {
			CommandLine.test_parameter_count(LB, PSQL, Variables.get(PSQL), 1);
			psql_file = Variables.get(PSQL);
			LB.notice(" * PSQL config file  : " + psql_file);
		} else {
			LB.error("Must specify psql config file with the -" + PSQL + " flag");
			usage();
		}
		
		if (Variables.containsKey(DBNAME)) {
			CommandLine.test_parameter_count(LB, DBNAME, Variables.get(DBNAME), 1);
			db_name= Variables.get(DBNAME);
			LB.notice(" * PSQL Database name: " + db_name);
		} else {
			LB.error("Must specify psql database name with the -" + DBNAME + " flag");
			usage();
		}
		
		if (Variables.containsKey(CONF)) {
			CommandLine.test_parameter_count(LB, CONF, Variables.get(CONF), 1);
			conf_file = Variables.get(CONF);
			LB.notice(" * Config file       : " + conf_file);
		} else {
			LB.error("Must specify config file with the -" + CONF + " flag");
			usage();
		}
		
		if (Variables.containsKey(SAMPLE_DB)) {
			CommandLine.test_parameter_count(LB, SAMPLE_DB, Variables.get(SAMPLE_DB), 0);
			sampledb = true;
			LB.notice(" * external sampledb : yes");
		} else {
			sampledb= true;				//default to dropping -1 quality reads.
			LB.notice(" * external sampledb : no");
		}

		
		Variables.remove(SAMPLES_RNA);
		Variables.remove(NORMALS_RNA);
		Variables.remove(SAMPLES_DNA);
		Variables.remove(NORMALS_DNA);
		Variables.remove(INPUT_DIR);
		Variables.remove(PSQL);
		Variables.remove(CONF);
		Variables.remove("output");
		Variables.remove(DBNAME);
		Variables.remove(SAMPLE_DB);

		Iterator<String> keys = Variables.keySet().iterator();
		if (keys.hasNext()) {
			LB.error("Could not process the following flags:");
			for (String k : new IterableIterator<String>(keys)) {
				LB.error("  * " + k);
			}
			LB.die();
		}
	}

	private static void usage() {
		LB.notice("This program requires the following parameters:");
		LB.notice("-" + SAMPLES_DNA);
		LB.notice("-" + NORMALS_DNA);
		LB.notice("-" + SAMPLES_RNA);
		LB.notice("-" + NORMALS_RNA);
		LB.notice("-" + CONF);
		LB.notice("-" + PSQL);
		LB.notice("-" + DBNAME);
		LB.notice("-input");
		LB.notice("-output");
		LB.notice("-sampledb (optional)");
		LB.die();
	}


	/**
	 * @param args
	 */

	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Custom Analysis 3", "$Revision: 3614 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}

		parse_input(Variables);									//interprets command line args.
		//assert(Variables != null);


//		int sizeOfAll = samplesDNA.length + samplesRNA.length + normalsDNA.length + normalsRNA.length;


		HashMap<Integer, String[]>[] sR = null;
		HashMap<Integer, String[]>[] sD = null;
		HashMap<Integer, String[]>[] nR = null;
		HashMap<Integer, String[]>[] nD = null;

		HashMap<String, int[]> byGene = new HashMap<String,int[]>();

		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");	// build the Ensembl interface
		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens, psql_file, sampledb);
		FileOut fo = new FileOut(LB, output_path + "summary.snprpt", false);
		
		for (String chr : chromosomes) {
			LB.debug("chromosome " + chr);
			sR = getHM(samplesRNA, chr);
			sD = getHM(samplesDNA, chr);
			nR = getHM(normalsRNA, chr);
			nD = getHM(normalsDNA, chr);

			//create a hashSet of all the unique values in the sample RNA.
			HashSet<Integer> snvOfInterest = getHS(sR);
			LB.notice("Total snps of interest in RNA: " + snvOfInterest.size());

			if (!output_path.endsWith(System.getProperty("file.separator"))) {
				output_path = output_path.concat(System.getProperty("file.separator"));
			}
			int snps_remaining = 0;
			for (Integer snpid : snvOfInterest) {
				int numControlR =getcount(nR, snpid);
				int numControlD =getcount(nD, snpid);
				if (numControlR + numControlD > 0) {
					continue;
				}
				
				
				//TODO: Replace get cancer/normal count.
//				Tuple<Integer,Integer> cn = sir.getCancerNormalCount(snpid);	
//				if (cn.get_second() > 5) {
//					continue;
//				}
				
				int numSampR = getcount(sR, snpid);
				int numSampD = getcount(sD, snpid);

				snps_remaining += 1;
				
				StringBuffer s = new StringBuffer();

				s.append(snpid + "\t" + numSampR + "\t" + numSampD + "\t"
						+ numControlR + "\t" + numControlD);
				String[] summary = getSummary(sR, snpid);
				for (String sum : summary) {
					s.append("\t" + sum);
				}
				fo.writeln(s.toString());
				//LB.debug(s);
				final int field14 = 14;
				int[] which_samples = null;
				if (byGene.containsKey(summary[field14])) {
					which_samples = byGene.get(summary[field14]);
				} else {
					which_samples = new int[samplesRNA.length];
				}

				for (int i = 0; i < samplesRNA.length; i++) {
					if (sR[i].containsKey(snpid)) {
						which_samples[i] = 1;
					}
				}
				byGene.put(summary[field14], which_samples);
				
			}
			LB.notice("After filtering, there are " + snps_remaining + " SNVs remaining.");
		}
		fo.close();
		sir.close();
		psqlu.close();


		fo = new FileOut(LB, output_path + "bygene.snprpt", false);
		Iterator<String> keys = byGene.keySet().iterator();
		for (String k : new IterableIterator<String>(keys)) {
			StringBuffer sb = new StringBuffer();
			sb.append(k);
			int[] which_samples = byGene.get(k);
			int sum = 0;
			for (int i = 0; i < samplesRNA.length; i++) {
				sb.append("\t" + which_samples[i]);
				if (which_samples[i] != 0) {
					sum += 1;
				}
			}
			fo.writeln(sum + "\t" + sb.toString());
		}

		fo.close();
		LB.close();
	}


	private static int getcount(HashMap<Integer, String[]>[] maps, int snpid) {
		int count = 0;
		for (HashMap<Integer,String[]> m : maps) {
			if (m.containsKey(snpid)) {
				count++;
			}
		}
		return count;
	}
	private static String[] getSummary(HashMap<Integer, String[]>[] maps, int snpid) {
		for (HashMap<Integer,String[]> m : maps) {
			if (m.containsKey(snpid)) {
				return m.get(snpid);
			}
		}
		return null;
	}

	@SuppressWarnings("unchecked")
	private static HashMap<Integer,String[]>[] getHM(String[] samplelist, String chr) {
		int i = 0;
		HashMap<Integer, String[]>[] map = new HashMap[samplelist.length];
		for (String file : samplelist) {
			map[i] = new HashMap<Integer,String[]>();
			FileIn fi = new FileIn(LB, inputDir + System.getProperty("file.separator")
					+ file + System.getProperty("file.separator")
					+ chr + ".snps.rpt.summary","\t" , true);
			while (true) {
				String[] line = fi.get_next();
				if (line == null) {
					break;
				}
				if (line[0].equals("snp id")) {
					continue;
				}

				if (map[i].containsKey(Integer.valueOf(line[0]))) {
					//skip;
				} else {
					map[i].put(Integer.valueOf(line[0]), line);
				}
			}
			i+=1;
		}
		return map;
	}

	private static HashSet<Integer> getHS(HashMap<Integer, String[]>[] maps) {
		HashSet<Integer> t = new HashSet<Integer>();
		for (HashMap<Integer,String[]> m : maps) {
			Iterator<Integer> keys = m.keySet().iterator();
			for (int k : new IterableIterator<Integer>(keys)) {
				if (!t.contains(k)) {
					t.add(k);
				}
			}
		}
		return t;
	}

}
