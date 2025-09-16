package src.projects.VariationDatabase;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;

import org.ensembl.datamodel.Gene;
import org.ensembl.datamodel.Location;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.HTMLOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.SNPsInRegion;
import src.projects.VariationDatabase.objects.EnsemblMaps;


// ESCA-JAVA0100: ignore too many non-final fields
/**
 * Script for retriveing SNP information from Gene sets.
 * @author afejes
 * @version $Revision: 3505 $
 */
public class Get_SNPs_name_by_set {
	
	private Get_SNPs_name_by_set() {}

	private static String conf_file;
	private static String psql_file;
	private static boolean sampledb;
	private static String db_name;
	private static String input_file;
	private static int min_cov;
	private static int min_obs;
	private static float min_percent;
	private static float percent_diff;
	private static float max_n_ratio;
	private static String out_file;
	
	private static Log_Buffer LB = null;
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_FILE	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_IN_FILE	[ParseInput.FIELD_NAME]);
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
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 		= 					pi.get(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		db_name			= 					pi.get(ParseInput.PARAM_DB_NAME			[ParseInput.FIELD_NAME]);
		conf_file 		= 					pi.get(ParseInput.PARAM_CONF			[ParseInput.FIELD_NAME]);
		input_file		= 					pi.get(ParseInput.PARAM_IN_FILE			[ParseInput.FIELD_NAME]);
		out_file		= 					pi.get(ParseInput.PARAM_OUT_FILE		[ParseInput.FIELD_NAME]); 
		min_cov	 		= Integer.valueOf(	pi.get(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]));
		min_obs	 		= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]));
		min_percent 	= Float.valueOf(	pi.get(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]));
		percent_diff 	= Float.valueOf(	pi.get(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]));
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
		LB.Version("Get SNVs name by set", "$Revision: 3505 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		
		
		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");// build the Ensembl interface
		EnsemblMaps map = new EnsemblMaps(LB, ens);
		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens, psql_file, sampledb);
		FileOut full = new FileOut(LB, out_file, false);
		FileOut summary = new FileOut(LB, out_file + ".summary", false);
		HTMLOut html = new HTMLOut(LB, out_file + ".html");
		full.writeln(SNPsInRegion.fullHeader());
		summary.writeln(SNPsInRegion.summaryHeader());
		
		html.head_standard();
		html.newtable();
		SNPsInRegion.htmlHeader(html);
		
		BufferedReader br = null;
		try {
			br = new BufferedReader(new FileReader(input_file));
		} catch (FileNotFoundException fnfe) {
			LB.error("Could not open file: " + input_file);
			LB.die();
		}
		assert(br != null);

		/*variables*/ 		
		
		int linecount = 0;
		String line = null;
		try {
			while ((line = br.readLine()) != null) {
				List<Gene> genes = Ensembl.get_genes(line); 
				for (Gene g : genes) {
					LB.notice("Gene: " + g.getDisplayName());
					Location l = g.getLocation();
					sir.get_snps(null, l.getSeqRegionName(), l.getStart(), l
							.getEnd(), min_obs, min_cov, min_percent,
							max_n_ratio, percent_diff, false, map, full,
							summary, html);
				}
			}
		} catch (IOException io) {
			LB.error("Error occured on line " + linecount);
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}
			
		html.endtable();
		
		full.close();
		summary.close();
		html.close();
		map.close();
		psqlu.close();
		ens.destroy();
		LB.close();
	}
	
	
}
