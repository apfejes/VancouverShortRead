package src.variant_predictor;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;

import org.ensembl.datamodel.Exon;
import org.ensembl.datamodel.Gene;


import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.analysisTools.SNP_Analysis;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;
import src.projects.VariationDatabase.objects.EnsemblMaps;


/**
 * 
 * @author afejes
 * @version 1.0
 */



public class VariantPredictor {

	private VariantPredictor() {}
	
	
	private static String input_file;
	private static String out_file;
	private static String conf_file;
	private static Log_Buffer LB = null;

	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_OUT_FILE	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_IN_FILE	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
		
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		input_file 		= 					pi.get(ParseInput.PARAM_IN_FILE		[ParseInput.FIELD_NAME]);		
		out_file		= 					pi.get(ParseInput.PARAM_OUT_FILE	[ParseInput.FIELD_NAME]);
		conf_file		= 					pi.get(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
	}
	
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Get SNVs by region", "$Revision: 3403 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);

		ArrayList<SNP> VSNP = new ArrayList<SNP>();
		FileIn fi = new FileIn(LB, input_file, "\t", false);
		while (true) {
			String[] line = fi.get_next();
			if (line == null) {
				break;
			} else {
				SNP s = new SNP(line[0], //chr
						Integer.valueOf(line[1]),  	//pos
						line[3].charAt(0),  	//alt
						line[2].charAt(0),  	//cannon,
						-1,			//obs_snp
						-1,			//obs_ref
						-1, 		//total
						-1, 		//misc
						-1d,			//quality
						-1, 		//hetrozygous
						-1,			//id
						-1,			//cancer_count
						-1,			//normal_count
						-1			// aligner_id
						);
				VSNP.add(s); 
			}
		}
		fi.close();
		

		
		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");// build the Ensembl interface
		EnsemblMaps map = new EnsemblMaps(LB, ens);
		
		ArrayList<String> r = core_predictor(map, VSNP);
		
		FileOut full = new FileOut(LB, out_file, false);
			
		for (String s : r) {
			full.writeln(s);
		}
			
		full.close();
		LB.close();
	}
	
	
	
	
	
	private static ArrayList<String> core_predictor(EnsemblMaps map, ArrayList<SNP> t) {

		ArrayList<String> results = new ArrayList<String>();

		SNP[] to_print = t.toArray(new SNP[t.size()]);
		t.clear();
		Arrays.sort(to_print);

		HashSet<String> seq_summary = new HashSet<String>();
		int count = 0;

		for (SNP s : to_print) {
			
			LB.debug(s.toString());
			
			count += 1;
			String chr = s.get_chromosome();
			int pos = s.get_position();
			char ref = s.get_snp_cannonical();
			char alt = s.get_new_base();
			int id = s.get_id();

			if (s.get_id() == -1) {
				id = count;
			}

			// ESCA-JAVA0049: ignore nesting
			if (chr.endsWith("_random")) {
				results.add(id + "\t" + chr + "\t" + pos + "\t" + ref + "\t"	+ alt + "\tnot-annotated");
			} else {
				ArrayList<Gene> ge = map.get_genes(chr, pos);
				if (ge != null && ge.size() > 0) {
					ArrayList<Exon> ex = map.get_exons(chr, pos);
					if (ex != null && ex.size() > 0) {
						ArrayList<String> summaries = SNP_Analysis.is_coding(LB, ex, chr, s.get_position(), 
								s.get_snp_cannonical(), s.get_new_base());
						if (summaries.isEmpty()) {
							results.add(id + "\t" + chr + "\t" + pos + "\t" + ref + "\t" + alt + "\tnon-coding");
						} else {
							for (String str : summaries) {
								if (str.contains("ns")) {
									results.add(id + "\t" + chr + "\t" + pos + "\t" + ref + "\t" + alt + "\texon\t" + str);
								}
								if (str.contains("syn:")) {
									results.add(id + "\t" + chr + "\t" + pos + "\t" + ref + "\t" + alt + "\texon\tnon-synonymous");
								}
								if (str.contains("UTR")) {
									results.add(id + "\t" + chr + "\t" + pos + "\t" + ref + "\t" + alt + "\texon\tUTR");
								}
							}
						}
						summaries.clear();
					} else {
						results.add(id + "\t" + chr + "\t" + pos + "\t" + ref + "\t" + alt + "\tintron\n");
						// LB.debug("writing intron");
						for (Gene g : ge) {
							if (!seq_summary.contains(g.getDisplayName())) {
								seq_summary.add(g.getDisplayName());
							}
						}
					}
				} else {
					// LB.debug("writing none");
					results.add(id + "\t" + chr + "\t" + pos + "\t" + ref + "\t" + alt + "\tnone");
				}
			}
		}
		return results;
	}

}
