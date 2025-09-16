package src.projects.VariationDatabase;

import java.util.ArrayList;
import java.util.HashMap;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.ParseInput;
import src.lib.Time;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.HTMLOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;
import src.lib.objects.Tuple;
import src.projects.VariationDatabase.libs.IndelsInRegion;
import src.projects.VariationDatabase.libs.JunctionSnps;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.SNPsInRegion;
import src.projects.VariationDatabase.objects.EnsemblMaps;


/**
 * Get Snps from Variation database, filtering out those that are found in the normals.
 * @author afejes
 * @version $Revision: 3719 $
 *
 */
// ESCA-JAVA0100:
public class ExperimentalRecord {

	private ExperimentalRecord() {}
	
	private static String psql_file;
	private static String db_name;
	private static boolean sampledb;
	private static String conf_file;
	private static String out_path;
	private static String library;
	private static int min_obs;
	private static int min_cov;
	private static float min_percent;
	private static float percent_diff;
	private static float max_n_ratio;
	private static boolean reportNoncodingIndels;
	private static String chr;
	 
	private static Log_Buffer LB = null;

	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_LIB		[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLEDB		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_REPORT_NONCODING_INDELS	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CHR            [ParseInput.FIELD_NAME]);
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 	= 					pi.get(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		db_name 	= 					pi.get(ParseInput.PARAM_DB_NAME			[ParseInput.FIELD_NAME]);
		conf_file 	= 					pi.get(ParseInput.PARAM_CONF			[ParseInput.FIELD_NAME]);
		out_path	= 					pi.get(ParseInput.PARAM_OUT_PATH		[ParseInput.FIELD_NAME]);
		min_cov	 	= Integer.valueOf(	pi.get(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]));
		min_obs	 	= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]));
		min_percent	= Float.valueOf(	pi.get(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]));
		percent_diff= Float.valueOf(	pi.get(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]));
		max_n_ratio	= Float.valueOf(	pi.get(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]));
		library 	= 					pi.get(ParseInput.PARAM_LIB				[ParseInput.FIELD_NAME]);
		sampledb 	= 					pi.get_flag(ParseInput.PARAM_SAMPLEDB	[ParseInput.FIELD_NAME]);
		reportNoncodingIndels = pi.get_flag(ParseInput.PARAM_REPORT_NONCODING_INDELS[ParseInput.FIELD_NAME]);
		chr         =                   pi.get(ParseInput.PARAM_CHR             [ParseInput.FIELD_NAME]);
	}
		
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Experimental Record Generator", "$Revision: 3719 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}

		parse_input(Variables);										//interprets command line args.
		assert(Variables != null);


		if (!out_path.endsWith(System.getProperty("file.separator"))) {
			out_path = out_path.concat(System.getProperty("file.separator")).trim();
		}
		
		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");	// build the Ensembl interface
		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);

		/* Get library Specific information */
		int[] library_id = new int[1];
		library_id[0] = psqlu.get_library_id(library);

		EnsemblMaps map = new EnsemblMaps(LB, ens);
		
		/* work by chromosome*/
		long progStart = System.currentTimeMillis();

		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens, psql_file, sampledb);
		IndelsInRegion.setPSQLutils(psqlu);			
		
		for (int current_chromosome = 0; current_chromosome < ens.get_number_of_chromosomes(); current_chromosome++) {
	
			long start = System.currentTimeMillis();
			String chr_name = ens.get_chr_filename(current_chromosome);
			if (chr != null && ! chr_name.equals(chr)) {
                continue;
            }
			LB.notice("* Starting Processing on chromosome " + chr_name);
			//Collections.sort(temp_exons);
			LB.notice("\t" + Time.TimeTaken(start) + "\t\t\ttotal: " + Time.TimeTaken(progStart));
			
			/* process indels */
			
			start = System.currentTimeMillis();
			FileOut ifo = new FileOut(LB, out_path + chr_name + ".indels.rpt", false);
			LB.notice(" * Processing Indels");
			ArrayList<Indel> indels = IndelsInRegion.getIndelsLibsChr(library_id, chr_name);
			
			if (indels.size() == 0) {
				ifo.writeln("no indel records found in the database for the current library");
			} else {
				ArrayList<String> indelsAnno = IndelsInRegion.annotationIndels(indels, map, !reportNoncodingIndels);
				indels.clear();

				//ifo.writeln();
				ifo.writeln(Indel.header() + "\tcancer_samples\tnormal_samples\tDbsnp\tAligner\tIndel.Caller");
				for (String i : indelsAnno) {
					ifo.writeln(i);
				}
				indelsAnno.clear();
			}
			ifo.close();
			LB.notice("\t" + Time.TimeTaken(start) + "\t\t\ttotal: " + Time.TimeTaken(progStart));
			
			/* process snps */	
			LB.notice(" * Processing SNPs");
			start = System.currentTimeMillis(); 
			
			FileOut full = new FileOut(LB, out_path + chr_name + ".snps.rpt", false);
			FileOut summary = new FileOut(LB, out_path + chr_name + ".snps.rpt.summary", false);
			HTMLOut html = new HTMLOut(LB, out_path + chr_name + ".html");
			
			full.writeln(SNPsInRegion.fullHeader());			//write out headers for both files.
			summary.writeln(SNPsInRegion.summaryHeader());
			
			html.head_standard();
			html.newtable();
			SNPsInRegion.htmlHeader(html);
			
			sir.get_snps_by_chromosome(library_id, chr_name, min_obs, min_cov,
					min_percent, max_n_ratio, percent_diff, false, map, full, summary, html);
			LB.notice("\t" + Time.TimeTaken(start) + "\t\t\ttotal: " + Time.TimeTaken(progStart));
			
			html.endtable();
			html.close();
			
			full.close();
			summary.close();
			
			/*process junction snps */
			LB.notice(" * Processing junction SNPs");
			start = System.currentTimeMillis();
			FileOut junction_full = new FileOut(LB, out_path + chr_name + ".junctions.rpt", false);
			FileOut junction_summary = new FileOut(LB, out_path + chr_name + ".junctions.rpt.summary", false);
			HTMLOut junction_html = new HTMLOut(LB, out_path + chr_name + ".junctions.html");
			
			junction_html.head_standard();
			junction_html.newtable();
			
			JunctionSnps.getJunctionSnps2 (LB, library_id, sir,
					chr_name, min_obs, min_cov, min_percent, map, junction_full,
					junction_summary, junction_html, false, 
					max_n_ratio, percent_diff);
			
			junction_html.endtable();
			junction_html.close();
			
			junction_full.close();
			junction_summary.close();
			
			LB.notice("\t" + Time.TimeTaken(start) + "\t\t\ttotal: " + Time.TimeTaken(progStart));
			
		}

		sir.close();
		IndelsInRegion.close();
		psqlu.close();

		
		map.close();
		ens.destroy();
		LB.close();
	}
	
}
