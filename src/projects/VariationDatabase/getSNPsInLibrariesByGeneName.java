package src.projects.VariationDatabase;
 
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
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
import src.projects.VariationDatabase.libs.VariationDButils;
import src.projects.VariationDatabase.objects.EnsemblMaps;

// ESCA-JAVA0100: ignore too many non-final fields.
/**
 * This code gets a list of Variants by gene name.
 * @author alirezak
 * @version $Revision: 3403 $
 */
public class getSNPsInLibrariesByGeneName {
	
	private getSNPsInLibrariesByGeneName() {}

	private static String conf_file;
	private static String psql_file;
	private static String db_name;
	private static String out_path;
	private static String[] gene;
	private static int min_cov;
	private static int min_obs;
	private static float min_percent;
	private static float percent_diff;
	private static float max_n_ratio;
	private static String[] libNames;
	
	private static Log_Buffer LB = null;
	
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONF			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_PATH		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_GENE			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_LIB [ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]);
	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 		= 					pi.get(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		db_name			= 					pi.get(ParseInput.PARAM_DB_NAME			[ParseInput.FIELD_NAME]);
		conf_file 		= 					pi.get(ParseInput.PARAM_CONF			[ParseInput.FIELD_NAME]);
		out_path		= 					pi.get(ParseInput.PARAM_OUT_PATH		[ParseInput.FIELD_NAME]); 
		min_cov	 		= Integer.valueOf(	pi.get(ParseInput.PARAM_MINCOV			[ParseInput.FIELD_NAME]));
		min_obs	 		= Integer.valueOf(	pi.get(ParseInput.PARAM_MINOBS			[ParseInput.FIELD_NAME]));
		min_percent 	= Float.valueOf(	pi.get(ParseInput.PARAM_MINPERCENT		[ParseInput.FIELD_NAME]));
		gene			= 					pi.get(ParseInput.PARAM_GENE			[ParseInput.FIELD_NAME]).split("\\.");
		percent_diff	= Float.valueOf(	pi.get(ParseInput.PARAM_PERCENT_DIFF	[ParseInput.FIELD_NAME]));
		max_n_ratio		= Float.valueOf(	pi.get(ParseInput.PARAM_MAX_NORM_RAT	[ParseInput.FIELD_NAME]));
		libNames 		= 					pi.get(ParseInput.PARAM_LIB				[ParseInput.FIELD_NAME]).split("\\.");
	}
	
	

	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Get SNVs by Name", "$Revision: 3403 $");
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
		VariationDButils.init(LB, psqlu);
		LB.notice("snp_id \tchr \tposition");
		LB.notice("\tlibrary \ts_cov \tcov. \tcancer");
		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens, psql_file, false);	
//		ArrayList<String> r = new ArrayList<String>();		
		HashSet <Integer> list = VariationDButils.getLibraryIDByName(new HashSet <String> (Arrays.asList(libNames)));
		int[] libIds = new int[list.size()];
		int j = 0;
		for (int i:list){
			libIds[j++] = i;
		}
		for (String gene_name: gene) {
			
			List<Gene> genes = Ensembl.get_genes(gene_name);
			for (Gene g : genes) {
				
				Location l = g.getLocation();
				String current_chromosome = l.getSeqRegionName();
				LB.notice("Gene: " + g.getDisplayName() + " (" + g.getAccessionID() +
						") - chr " + current_chromosome);
				FileOut full = new FileOut(LB, out_path + g.getDisplayName() + ".rpt", false);
				FileOut summary = new FileOut(LB, out_path + g.getDisplayName() + ".rpt.summary", false);
				HTMLOut html = new HTMLOut(LB, out_path + g.getDisplayName() + ".html");
				
				html.head_standard();
				html.newtable();
				SNPsInRegion.htmlHeader(html);
				
				full.writeln(SNPsInRegion.summaryHeader());
				summary.writeln(SNPsInRegion.summaryHeader());

				sir.get_snps(libIds, current_chromosome, l.getStart(),
						l.getEnd(), min_obs, min_cov, min_percent, max_n_ratio,
						percent_diff, false, map, full, summary, html);		

				html.endtable();
				html.close();
				
				full.close();
				summary.close();
			}
		}
		LB.notice("All genes processed.");
		map.close();
		sir.close();
		psqlu.close();
		ens.destroy();
		LB.close();
	}
	
	
}
