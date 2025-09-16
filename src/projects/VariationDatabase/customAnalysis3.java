package src.projects.VariationDatabase;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;
//import java.sql.ResultSet;
import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;

import org.ensembl.datamodel.Exon;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.analysisTools.SNP_Analysis;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.objects.EnsemblMaps;



/**
 * Custom Analysis for post processing.
 * @author afejes
 * @version $Revision: 3403 $
 */
public class customAnalysis3 {

	
	private customAnalysis3() {}
	
	private static String[] data_files;
	private static String conf_file;
	private static String psql_file;
	private static String db_name;
	private static String output_path;

	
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
		
		if (Variables.containsKey("files")) {
			data_files = Variables.get("files").split(",");
			if (data_files == null || data_files.length == 0) {
				LB.error("-input flag must be followed by a list of files to process");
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
		
		
		
		if (Variables.containsKey("conf")) {
			CommandLine.test_parameter_count(LB, "conf", Variables.get("conf"), 1);
			conf_file = Variables.get("conf");
			LB.notice(" * Config file       : " + conf_file);
		} else {
			LB.error("Must specify config file with the -conf flag");
			usage();
		}
		
		if (Variables.containsKey("psql")) {
			CommandLine.test_parameter_count(LB, "psql", Variables.get("psql"), 1);
			psql_file = Variables.get("psql");
			LB.notice(" * PSQL conf file    : " + psql_file);
		} else {
			LB.error("Must specify psql connection configuration file with the -psql flag");
			usage();
		}
		
		if (Variables.containsKey("db_name")) {
			CommandLine.test_parameter_count(LB, "db_name", Variables.get("db_name"), 1);
			db_name = Variables.get("db_name");
			LB.notice(" * PSQL Database name: " + db_name);
		} else {
			LB.error("Must specify psql database name with the -db_name flag");
			usage();
		}
		
		Variables.remove("conf");
		Variables.remove("psql");		
		Variables.remove("db_name");
		Variables.remove("files");
		Variables.remove("output");
		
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
		LB.notice("-files");
		LB.notice("-conf");
		LB.notice("-psql");
		LB.notice("-db_name");
		LB.notice("-output");
		LB.die();
	}

	private static String process_end(PSQLutils psql, EnsemblMaps map, int SNP_id) {
		String r = "";
		
		//get snpid
		String QueryOut = "select " /*genome, */ 
			+ "chromosome, position, canonical, observed from snp where snp_id='" + SNP_id + "'";
		//LB.debug(QueryOut);
		//use snpid to get snp location
		ResultSet rsOa = psql.select_statement(QueryOut);
		PSQLutils.do_next(rsOa);
			
		String chr = PSQLutils.get_field_String(rsOa, "chromosome"); 
		//ignore "genome" flag
		//String gen = PSQLutils.get_field_String(rsOa, "genome"); 
		int pos = PSQLutils.get_field_Integer(rsOa, "position");
		char canonical = PSQLutils.get_field_String(rsOa, "canonical").charAt(0);
		char alt = PSQLutils.get_field_String(rsOa, "observed").charAt(0);
		
		//use location to check if the snp is protein coding or not.
		ArrayList<Exon> exons = map.get_exons("chr" + chr, pos);
		
		if (exons != null && exons.size() > 0) {
			r = r.concat("\t" + exons.size() + " exons\n");
			ArrayList<String> summaries = SNP_Analysis.is_coding(LB, exons, chr, pos, canonical, alt);
			for (String s : summaries) {
				r = r.concat(s + "\n");
			}			
		} else {
			r = r.concat("\tno overlaping exons\n");
		}		
		return r;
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
		LB.Version("Custom Analysis 3", "$Revision: 3403 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		//assert(Variables != null);
		
		PSQLutils psql = new PSQLutils(LB, psql_file, db_name);
		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");				// build the Ensembl interface
		EnsemblMaps map = new EnsemblMaps(LB, ens);
		
		// ESCA-JAVA0049:
		String line = null;
		
		
		for (String df : data_files) {
			BufferedReader br = null;
			try {
				br = new BufferedReader(new FileReader(df));
			} catch (FileNotFoundException fnfe) {
				LB.error("Could not open file: " + df);
				LB.die();
			}
			assert(br != null);
			/*variables*/ 		
			
			String output_name = df.substring(df.lastIndexOf("/")+1, df.lastIndexOf("."));
			FileOut fo_all = new FileOut(LB, output_path + output_name + "_all.rpt", false);
			FileOut fo_cancer = new FileOut(LB, output_path + output_name + "_cancer.rpt", false);
			FileOut fo_filter = new FileOut(LB, output_path + output_name + "_filter.rpt", false);
			FileOut fo_filter_ns = new FileOut(LB, output_path + output_name + "_filter_ns.rpt", false);
			
			int linecount = 0;
			try {
				while ((line = br.readLine()) != null) {
					
					linecount += 1;
					String r = "";
					String[] elements = line.split("\t");					
					if (elements[0].contains("Set:")) {
						String[] t = elements[0].split(" ");
						ArrayList<Integer> snpids = new ArrayList<Integer>();
						if (t[3].contains("-")) {
							t = t[3].split("-");
							for (String w : t) {
								snpids.add(Integer.valueOf(w));
							}
						} else {
							snpids.add(Integer.valueOf(t[3]));
						}
						for (int z : snpids) {
							r = process_end(psql, map, z);
						}
						LB.notice(line);
						fo_all.writeln(line);
						fo_all.writeln(r);
						String[] qqq = elements[3].split(" ");
						
						int sss = Integer.valueOf(qqq[1]);
						if (sss == 0) {
							fo_cancer.writeln(line);
							fo_cancer.writeln(r);
						} 
						
						double ratio = Double.valueOf(elements[5]);
						if (ratio > 1) {
							fo_filter.writeln(line);
							fo_filter.writeln(r);
							if (r.contains("ns:")) {
								fo_filter_ns.writeln(line);
								fo_filter_ns.writeln(r);
							}
						}
					} else {
						//ignore the line - it's not going to be used here.
					}
				}
				
			} catch (IOException io) {
				LB.error("Error occured on line " + linecount);
				LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
				LB.die();
			}
			
			fo_all.close();
			fo_cancer.close();
			fo_filter.close();
			fo_filter_ns.close();
			
			try {
				br.close();
			} catch (IOException ioe) {
				LB.error("Could not close file: " + df);
				LB.die();
			}
			
			
		}

		map.close();
		ens.destroy();
		psql.close();
		LB.close();
	}

}
