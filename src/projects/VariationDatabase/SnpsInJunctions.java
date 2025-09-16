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

// ESCA-JAVA0100: ignore too many non-final variables
/**
 * This class gets a list of junctions from a BED format file, and looks for SNPS in the database that are found in these regions.
 * library IDs and files are hardcoded.
 * @author afejes
 * @version $Revision: 3505 $
 */
public class SnpsInJunctions {

	private SnpsInJunctions() {}
	
	private static String psql_file;
	private static String db_name;
	private static String conf_file;
	private static String out_file;
//	private static String junction_file;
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
		add(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_SAMPLEDB		[ParseInput.FIELD_NAME]);
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 		= 					pi.get(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		db_name 		= 					pi.get(ParseInput.PARAM_DB_NAME			[ParseInput.FIELD_NAME]);
		conf_file 		= 					pi.get(ParseInput.PARAM_CONF			[ParseInput.FIELD_NAME]);
		out_file		= 					pi.get(ParseInput.PARAM_OUT_FILE		[ParseInput.FIELD_NAME]);
		min_cov			= Integer.valueOf(	pi.get(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]));
		min_obs			= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]));
		min_percent		= Float.valueOf(	pi.get(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]));
		percent_diff	= Float.valueOf(	pi.get(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]));
		max_n_ratio 	= Float.valueOf(	pi.get(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]));
		sampledb 		= 					pi.get_flag(ParseInput.PARAM_SAMPLEDB	[ParseInput.FIELD_NAME]);
	}
	
	
	
	public static void main(String[] args) {
		
		/* Initializer Log Buffer */
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("SNPS in Junctions", "$Revision: 3505 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);										//interprets command line args.
		assert(Variables != null);
	
		
		/* Init Exon List */
		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");					// build the Ensembl interface
		String[] j = null;
		
		
		EnsemblMaps map = new EnsemblMaps(LB, ens);
		
		/* Init file input/output */
		FileOut full = new FileOut(LB, out_file, false);
		FileOut summary = new FileOut(LB, out_file + ".summary", false);
		HTMLOut html = new HTMLOut(LB, out_file + ".html");
		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens, psql_file, sampledb);

		FileIn junctions = new FileIn(LB, 
				"/projects/wtsspipeline/resources/Homo_sapiens/bfa_NCBI-36.1/" +
				"junction_concat/no_chr/knownGene_refGene_ensGene/junctions_36.bed.gz", "\t" , true);
		int[] Library_ids = {1018,1019,1020};

		html.head_standard();
		html.newtable();
		SNPsInRegion.htmlHeader(html);
		
		/* run main loop */
		int c = 0;
		while (true) {
			c++;
			if (c % 2000 == 0) {
				LB.notice(c + " junctions processed");
			}
			j = junctions.get_next();
			if (j == null) {
				break;
			}
			if (j[0].startsWith("track")) {
				//LB.debug(j[0]);
				continue;
			}
//			LB.debug(j[0]);
//			LB.debug("len : " + j.length);
//			LB.debug(j[3] + "\t" + j[5]);
			String[] line = j[3].split(":");
			String chr = line[0];
			String[] posline = line[1].split("-");
			Integer start = Integer.valueOf(posline[0]);
			Integer end = Integer.valueOf(posline[1]);
			boolean dir = (j[5].equals("+")) ? true : false;
//			LB.debug("Line: " + chr + "\t" + start + "\t" + end + "\t" + ((dir) ? "fw" : "rv"));
			if (dir) {
				sir.get_snps(Library_ids, chr, start - 2, start + 2, min_obs,
						min_cov, min_percent, max_n_ratio, percent_diff, false,
						map, full, summary, html);
				sir.get_snps(Library_ids, chr, end - 2, end + 1, min_obs,
						min_cov, min_percent, max_n_ratio, percent_diff, false,
						map, full, summary, html);
			} else {
				sir.get_snps(Library_ids, chr, start - 1, start + 2, min_obs,
						min_cov, min_percent, max_n_ratio, percent_diff, false,
						map, full, summary, html);
				sir.get_snps(Library_ids, chr, end - 2, end + 2, min_obs,
						min_cov, min_percent, max_n_ratio, percent_diff, false,
						map, full, summary, html);
			}
		}
		
		
		html.endtable();

		sir.close();
		full.close();
		summary.close();
		map.close();
		html.close();
		//	so.close();
		psqlu.close();
		ens.destroy();
		LB.close();
	}
	
}
