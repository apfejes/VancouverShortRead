package src.projects.VariationDatabase;
 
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
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;
import src.projects.VariationDatabase.libs.IndelsInRegion;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.objects.EnsemblMaps;

// ESCA-JAVA0100: ignore too many non-final fields.
/**
 * This code gets a list of Indels by gene name (and library names). 
 * @author alirezak
 * @version $Revision: 3505 $
 */
public class getIndelsByGeneName {
	
	private getIndelsByGeneName() {}

	private static String conf_file;
	private static String psql_file;
	private static String db_name;
	private static String out_path;
	private static String[] gene;
	private static String[] libraries;
	private static Boolean reportNoncodingIndels;
	
	private static Log_Buffer LB = null;
	
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_CONF			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_PATH		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_GENE			[ParseInput.FIELD_NAME]);
	}
	};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_LIB			[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_REPORT_NONCODING_INDELS	[ParseInput.FIELD_NAME]);
	}
	};

	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 		= 					pi.get(ParseInput.PARAM_PSQL			[ParseInput.FIELD_NAME]);
		db_name			= 					pi.get(ParseInput.PARAM_DB_NAME			[ParseInput.FIELD_NAME]);
		conf_file 		= 					pi.get(ParseInput.PARAM_CONF			[ParseInput.FIELD_NAME]);
		out_path		= 					pi.get(ParseInput.PARAM_OUT_PATH		[ParseInput.FIELD_NAME]); 
		gene			= 					pi.get(ParseInput.PARAM_GENE			[ParseInput.FIELD_NAME]).split("\\.");
		if (pi.get(ParseInput.PARAM_LIB				[ParseInput.FIELD_NAME]) != null){
			libraries		= 					pi.get(ParseInput.PARAM_LIB				[ParseInput.FIELD_NAME]).split("\\.");
		} else {
			libraries = null;
		}
		reportNoncodingIndels = pi.get_flag(ParseInput.PARAM_REPORT_NONCODING_INDELS[ParseInput.FIELD_NAME]);
	}
	
	

	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Get Indels by Name (and libraries)", "$Revision: 3505 $");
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
		IndelsInRegion.setPSQLutils(psqlu);
		
		for (String gene_name: gene) {
			
			List<Gene> genes = Ensembl.get_genes(gene_name);
			for (Gene g : genes) {
				
				Location l = g.getLocation();
				String current_chromosome = l.getSeqRegionName();
				LB.notice("Gene: " + g.getDisplayName() + " (" + g.getAccessionID() +
						") - chr " + current_chromosome);
				FileOut full = new FileOut(LB, out_path + "/" + g.getDisplayName() + ".indel.rpt", false);
				
				ArrayList<Indel> indels = IndelsInRegion.getIndelsLibs(LB, libraries, current_chromosome, l.getStart(),	l.getEnd());
				if (indels == null || indels.size() == 0) {
					full.writeln("no indel records found in the database for the current gene in given libraries");
				} else {
					ArrayList<String> indelsAnno = IndelsInRegion.annotationIndels(indels, map, !reportNoncodingIndels);
					full.writeln(Indel.header() + "\tcancer_samples\tnormal_samples\tDbsnp\tAligner\tIndel.Caller");
					for (String i : indelsAnno) {
						full.writeln(i);
					}
				}
				full.close();
			}
		}
		LB.notice("All genes processed.");
		map.close();
		psqlu.close();
		ens.destroy();
		LB.close();
	}
	
	
}
