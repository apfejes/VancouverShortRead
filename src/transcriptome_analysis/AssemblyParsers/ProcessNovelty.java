package src.transcriptome_analysis.AssemblyParsers;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;


import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Utilities;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;




/**
 * Report Parsers is a class that parses input from various other reports
 * (expresson) and the Variation/Indel database creating SVG images representing
 * the possible transcripts for a visual analysis.
 * 
 * Filtering will be added to only produce images of genes of interest.
 * @version $Revision: 3193 $
 * @author afejes
 */
//ESCA-JAVA0100:
//ESCA-JAVA0136: ignore too many procedures in this class.
public class ProcessNovelty {

	private ProcessNovelty() {}
	
//	private static String conf_file;
//	private static String psql_file;
	private static String output_path;
//	private static String input_path;
	
	private static final int LOC_FIELD = 7;
	
	
	private static String[] normal_files = {"/projects/validations/transcriptome/BCT/HS1850/" +
													"Assembly/current/novelty/events_filtered.txt",
											"/projects/validations/transcriptome/BCT/HS2004/" +
													"Assembly/current/novelty/events_filtered.txt",
											"/projects/validations/transcriptome/BCT/HS2005/" +
													"Assembly/current/novelty/events_filtered.txt",
											"/projects/validations/transcriptome/BCT/HS2006/" +
													"Assembly/current/novelty/events_filtered.txt"};
	
	private static String[] cancer_files = {"/projects/validations/transcriptome/BCT/HS1623/" +
													"Assembly/current/novelty/events_filtered.txt",
											"/projects/validations/transcriptome/BCT/HS1745/" +
													"Assembly/current/novelty/events_filtered.txt",
											"/projects/validations/transcriptome/BCT/HS1804/" +
													"Assembly/current/novelty/events_filtered.txt",
											"/projects/validations/transcriptome/BCT/HS1849/" +
													"Assembly/current/novelty/events_filtered.txt"};
	
	private static String[] cancer_names = {"HS1623", "HS1745", "HS1804", "HS1849"};
	
/*
	private static int min_obs_normal;
	private static int min_obs_cancer;
	private static float min_percent;
	private static boolean drop_negative_quality;
*/
	
	private static Log_Buffer LB = null;

	
	
	
	
	private static void parse_input(HashMap<String, String> Variables) {
		if (Variables == null) {
			usage();
		}
		assert (Variables != null);

		if (Variables.containsKey("help")) {
			usage();
		}
		
/*		if (Variables.containsKey("conf")) {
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
*/		
		if (Variables.containsKey("output_path")) {
			CommandLine.test_parameter_count(LB, "output_path", Variables.get("output_path"), 1);
			output_path = Variables.get("output_path");
			if (!output_path.endsWith(System.getProperty("file.separator"))) {
				output_path = output_path.concat(System.getProperty("file.separator"));
			}
			LB.notice(" * Output path       : " + output_path);
		} else {
			LB.error("Must specify output path with the -output_path flag");
			usage();
		}
	
/*		if (Variables.containsKey("input_path")) {
			CommandLine.test_parameter_count(LB, "input_path", Variables.get("input_path"), 1);
			input_path = Variables.get("input_path");
			LB.notice(" * Input path        : " + input_path);
		} else {
			LB.error("Must specify input path with the -input_path flag");
			usage();
		}
		
		if (Variables.containsKey("min_obs_cancer")) {
			CommandLine.test_parameter_count(LB, "min_obs_cancer", Variables.get("min_obs_cancer"), 1);
			min_obs_cancer = Integer.valueOf(Variables.get("min_obs_cancer"));
			LB.notice(" * Min. obs. cancer  : " + min_obs_cancer);
		} else {
			min_obs_cancer= 0;
		}
		
		if (Variables.containsKey("min_obs_normal")) {
			CommandLine.test_parameter_count(LB, "min_obs_normal", Variables.get("min_obs_normal"), 1);
			min_obs_normal = Integer.valueOf(Variables.get("min_obs_normal"));
			LB.notice(" * Min. obs. normal  : " + min_obs_normal);
		} else {
			min_obs_normal= 0;
		}
		
		if (Variables.containsKey("min_percent")) {
			CommandLine.test_parameter_count(LB, "min_percent", Variables.get("min_percent"), 1);
			min_percent= Float.valueOf(Variables.get("min_percent"));
			LB.notice(" * Min. Percentage   : " + min_percent);
		} else {
			min_percent = 0;
		}
		
		if (Variables.containsKey("override_quality")) {
			CommandLine.test_parameter_count(LB, "override_quality", Variables.get("override_quality"), 0);
			drop_negative_quality = false;
			LB.notice(" * -ve q. flag reads : Using.");
		} else {
			drop_negative_quality = true;				//default to dropping -1 quality reads.
			LB.notice(" * -ve q. flag reads : Ignoring");
		}
		


		Variables.remove("conf");
		Variables.remove("psql");
	*/	
		Variables.remove("output_path");
	/*	Variables.remove("input_path");
		Variables.remove("samples");
		Variables.remove("controls");
		Variables.remove("samples_genome");
		Variables.remove("controls_genome");
		Variables.remove("min_obs_normal");
		Variables.remove("min_obs_cancer");
		Variables.remove("min_percent");import src.lib.ioInterfaces.FileOut;
		Variables.remove("override_quality");
*/		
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
		LB.notice("-conf");
		LB.notice("-psql");
		LB.notice("-output_path");
		LB.notice("-input_path");
		LB.notice("-samples");
		LB.notice("-controls");
		LB.notice("This program accepts the following parameters:");
		LB.die();
	}
	
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Report Parser", "$Revision: 3193 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);										//interprets command line args.
		assert(Variables != null);
		
/*		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");// build the Ensembl interface
		EnsemblMaps map = new EnsemblMaps(LB, ens);
		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens);
		IndelsByID idbi = new IndelsByID(psqlu);
		IndelsInRegion iir = new IndelsInRegion(psqlu);
*/
/*		//wrapped lines are indented
	id      type    contig  transcript      gene    exons   align_blocks    
		coord   splice  multi_3 size    orf     spanning_reads  contig_coverage contig_neighbor read_support    filter
	1       AS3     k34:334561      CENTD1.aApr07   CENTD1  33      2       
		chr4:35922773-35922846  GT-ag(U2/U12)   na      na      synon   2       2       0,1     passed  passed
	2       AS3     k46:237301      ANKRD28.tApr07  ANKRD28 3       2       
		chr3:15814482-15814693  GT-ag(U2/U12)   na      na      M1_K76delinsSQNWHEPSNCEGCPNALFFSPARGSYIPRSSSDLCHHWCKLYLTEIL$
	3       AS3     k40:1362573-,2033547+,1802567-  uc002hgg.1      NF1     11      4       
		chr17:26552555-26552642 GT-ag(U2/U12)   na      na      S421Vfs 3       3       112,92  passed  pas$
	4       AS3     k52:477475      spyjey.aApr07   spyjey  4       4       
		chr6:114055399-114055433        GT-ag(U2/U12)   na      na      na      3       3       14,1    passed  passed
	5       AS3     k40:1614054+,1701471-,2163875-  uc003xsj.2      TGS1    6       3       
		//chr8:56867811-56867879  GT-ag(U2/U12)   na      na      S453_G458del    3       3       86,0    pas	
*/		
		
		HashMap<String, ArrayList<String>> normalMaps = new HashMap<String, ArrayList<String>>();
		
		//read in all of the normal files into a hash.  (Genes, position)
		for (String file : normal_files) {
			FileIn fi = new FileIn(LB, file, "\t", true);
			String[] line = null;
			while ((line = fi.get_next()) != null) {
				String gene = line[4];
				String location = line[LOC_FIELD];
				if (gene.equals("gene") || gene.equals("na")) {
					continue;
				}
				LB.debug("gene = " + gene + "\tlocation = " + location);
				ArrayList<String> t = null;
				if (normalMaps.containsKey(gene)) {
					t = normalMaps.get(gene);
				} else {
					t = new ArrayList<String>();
				}
				t.add(location);
				normalMaps.put(gene, t);
			}
			
				
		}
		HashMap<String, ArrayList<String>> overlaps = new HashMap<String, ArrayList<String>>();
		
		
		int x = 0;
		for (String file : cancer_files) {
			
			FileIn fi = new FileIn(LB, file, "\t", true);
			FileOut fo = new FileOut(LB, output_path + cancer_names[x] + ".txt", false);
			
			String[] line = null;
			while ((line = fi.get_next()) != null) {
				String gene = line[4];
				String location = line[LOC_FIELD];
				if (gene.equals("gene") || gene.equals("na")) {
					continue;
				}
				//LB.debug("gene = " + gene + "\tlocation = " + location);
				ArrayList<String> t = null;
				if (normalMaps.containsKey(gene)) {
					t = normalMaps.get(gene);
				} else {
					fo.writeln(Utilities.ArrayToString(line));
					ArrayList<String> u = null;
					if (overlaps.containsKey(gene)) {
						u = overlaps.get(gene);
					} else {
						u = new ArrayList<String>();
					}
					u.add(cancer_names[x] + "\t" + Utilities.ArrayToString(line));
					overlaps.put(gene, u);
					continue;
				}
				boolean overlap = false;
				
				String[] l = location.split(":");
				String c_chr = l[0];
				String[] p = l[1].split("-");
				int c_start = Integer.valueOf(p[0]);
				int c_end = Integer.valueOf(p[1]);
				
				
				for (String zzz : t) {
					//deconvolute each string to chr, positions
					l = zzz.split(":");
					String n_chr = l[0];
					p = l[1].split("-");
					int n_start = Integer.valueOf(p[0]);
					int n_end = Integer.valueOf(p[1]);
					
					if (c_chr.equalsIgnoreCase(n_chr) && c_start <= n_end && c_end >= n_start) {
						overlap = true;
					}
					
					
					//check if it's overlapping
					
				}
				if (overlap) {
					continue;  		//reject this particular event;
				} else {			//if not overlapping any of the strings, then write out.
					fo.writeln(Utilities.ArrayToString(line));
					ArrayList<String> u = null;
					if (overlaps.containsKey(gene)) {
						u = overlaps.get(gene);
					} else {
						u = new ArrayList<String>();
					}
					u.add(cancer_names[x] + "\t" + Utilities.ArrayToString(line));
					overlaps.put(gene, u);
				}				
			}
			fi.close();
			fo.close();
			x+=1;
		}
		
		
		
		FileOut fo = new FileOut(LB, output_path + "summary.txt", false);
		int count = 0;
		Iterator<String> keys = overlaps.keySet().iterator();
		for (String g : new IterableIterator<String>(keys)) {
			
			
			ArrayList<String> d = overlaps.get(g);
//			LB.notice(count + "\t" + g + "\t" + d.size());
			HashSet<String> uniq = new HashSet<String>();
			for (String e : d) {
				

				String[] h = e.split("\t");
				uniq.add(h[0]);			
			}
			if (uniq.size() > 2) {
				count+=1;
				fo.writeln(count + "\t" + g + "\t" + d.size() + "\t" + uniq.size());
				for (String e : d) {
					fo.writeln("\t\t" + e);				
				}
			
			}
		}
		fo.close();
		
		
		
		LB.close();
	}

}