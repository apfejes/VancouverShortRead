package src.projects.VariationDatabase;

import java.util.ArrayList;
import java.util.HashMap;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.HTMLOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.SNPsInRegion;
import src.projects.VariationDatabase.objects.EnsemblMaps;

// ESCA-JAVA0100: ignore too many fields
/**
 * Main Class for interpreting SNPs from database, given many different forms of access
 * @author afejes
 * @version $Revision: 3505 $
 */

public class getSNPsInRegion {

	private getSNPsInRegion() {}
	
	private static String psql_file;
	private static String db_name;
	private static String conf_file;
	private static String input_file;
	private static String out_file;
	private static String chromosome;
	private static String start;
	private static String end;
	private static int min_obs;
	private static int min_cov;
	private static float min_percent;
	private static float percent_diff;
	private static float max_n_ratio;
	private static boolean sampledb;
	
	private static Log_Buffer LB = null;
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_FILE	[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_IN_FILE		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CHROMOSOME		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_START			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_END			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLEDB		[ParseInput.FIELD_NAME]);
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 		= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		db_name 		= 					pi.get(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
		conf_file 		= 					pi.get(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
		input_file 		= 					pi.get(ParseInput.PARAM_IN_FILE		[ParseInput.FIELD_NAME]);
		
		LB.debug("input_file: " + input_file);
		
		if (input_file == null) {
			chromosome	= 					pi.get(ParseInput.PARAM_CHROMOSOME	[ParseInput.FIELD_NAME]);
			start		= 					pi.get(ParseInput.PARAM_START		[ParseInput.FIELD_NAME]);
			end			= 					pi.get(ParseInput.PARAM_END			[ParseInput.FIELD_NAME]);
			if (chromosome == null || start == null || end == null) {
				LB.error("if input file is not used, then the -" +
						ParseInput.PARAM_CHROMOSOME	[ParseInput.FIELD_NAME] + ", -" + 
						ParseInput.PARAM_START		[ParseInput.FIELD_NAME] + " and -" +
						ParseInput.PARAM_END		[ParseInput.FIELD_NAME] + " flags must be used.");
				LB.die();
			} 
		} else {
			if (chromosome != null || start != null || end != null) {
				LB.error("if input file is used, then the -" +
						ParseInput.PARAM_CHROMOSOME	[ParseInput.FIELD_NAME] + ", -" + 
						ParseInput.PARAM_START		[ParseInput.FIELD_NAME] + " and -" +
						ParseInput.PARAM_END		[ParseInput.FIELD_NAME] + " flags will be ignored.");
			}
		}
		out_file		= 					pi.get(ParseInput.PARAM_OUT_FILE		[ParseInput.FIELD_NAME]); 
		min_cov	 		= Integer.valueOf(	pi.get(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]));
		min_obs	 		= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]));
		min_percent 	= Float.valueOf(	pi.get(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]));
		percent_diff	= Float.valueOf(	pi.get(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]));
		max_n_ratio		= Float.valueOf(	pi.get(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]));
		sampledb 		= 					pi.get_flag(ParseInput.PARAM_SAMPLEDB	[ParseInput.FIELD_NAME]);
	}
	
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Get SNVs by region", "$Revision: 3505 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		
		
		ArrayList<String[]> l = new ArrayList<String[]>();
		String[][] positions = null;
		// ESCA-JAVA0049: Ignore nesting in this case.
		if (input_file != null) {
			/* format:  Chromosome \t start \t end */
			FileIn fi = new FileIn(LB, input_file, "\t", true);  //must escape pipes
			while (true) {
				String[] line = fi.get_next();
				if (line == null) {
					break;
				} else {
					if (line[0].compareTo("") != 0 )  {
						String[] t = new String[3];
						t[0] = line[0];
						t[1] = line[1];
						if (line.length >2) {
							t[2] = line[2];
						} else {
							t[2] = line[1];
						}
						l.add(t); 
					}
				}
			}
		} else {
			String[] t = new String[3];
			t[0] = chromosome;
			t[1] = start;
			t[2] = end;
			l.add(t);
		}
		
		positions = l.toArray(new String[l.size()][3]);

		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");// build the Ensembl interface
		EnsemblMaps map = new EnsemblMaps(LB, ens);
		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens, psql_file, sampledb);

		FileOut full = new FileOut(LB, out_file, false);
		FileOut summary = new FileOut(LB, out_file + ".summary", false);
		HTMLOut html = new HTMLOut(LB, out_file + ".html");
		
		html.head_standard();
		html.newtable();
		SNPsInRegion.htmlHeader(html);
		
		full.writeln(SNPsInRegion.summaryHeader());
		summary.writeln(SNPsInRegion.summaryHeader());

		int count = 0;
		
		for (String[] s : positions) {
			count +=1;
			if (count % 100 == 0) {
				LB.notice(count + " snps processed");
			}
			sir.get_snps(null, s[0], Integer.valueOf(s[1]), Integer
					.valueOf(s[2]), min_obs, min_cov, min_percent, max_n_ratio,
					percent_diff, false, map, full, summary, html);
		}
		
		html.endtable();
		html.close();
		
		full.close();
		summary.close();
		map.close();
		sir.close();
		ens.destroy();
		psqlu.close();
		LB.close();
	}
	
}
