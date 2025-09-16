package src.projects.VariationDatabase;

import java.util.ArrayList;
import java.util.HashMap;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;
import src.projects.VariationDatabase.Iterators.Generic_SNP_Iterator;
import src.projects.VariationDatabase.libs.PSQLroutines;
/**
 * example file:
 * /archive/solexa1_4/analysis2/MT0023/meta_maq/302P8AAXX_8.snp
 * 
 *  
 *  NC_002755.2     4378023 T       G       255     114     1.00    63      62      K       22      T
NC_002755.2     4385802 N       G       157     83      1.00    63      62      S       107     C
NC_002755.2     4386614 A       M       36      21      1.00    63      6       A       65      C
NC_002755.2     4390730 G       A       255     117     1.00    63      62      R       33      G
NC_002755.2     4392545 G       A       255     104     1.00    63      62      M       54      C
NC_002755.2     4393168 T       G       255     142     1.00    63      62      N       67      N

 *  
 * @version $Revision: 3615 $
 * @author 
 */
// ESCA-JAVA0100:
public class SNP_Query {	
	
	 /*input variables*/
	private static String input_file;
	@SuppressWarnings("unused")
	private static String output_path;
	private static String psql_file;
	private static String db_name;
	@SuppressWarnings("unused")
	private static String name;
	private static String format;
	

	
	/*run statistics*/
	
	private SNP_Query() {}
	
	private static Log_Buffer LB = null;
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{
		add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_DB_NAME	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_IN_FILE	[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_FORMAT		[ParseInput.FIELD_NAME]);
		add(ParseInput.PARAM_NAME		[ParseInput.FIELD_NAME]);
	}};
	
	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
	{

	}};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psql_file 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		db_name 	= 					pi.get(ParseInput.PARAM_DB_NAME		[ParseInput.FIELD_NAME]);
		output_path	= 					pi.get(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
		input_file 	= 					pi.get(ParseInput.PARAM_IN_FILE		[ParseInput.FIELD_NAME]);
		name 		= 					pi.get(ParseInput.PARAM_NAME		[ParseInput.FIELD_NAME]);
		format 		=					pi.get(ParseInput.PARAM_FORMAT		[ParseInput.FIELD_NAME]);
	}
	
	
	
		
	/**
	 * Main function for processing Transcriptome data.
	 * 
	 * @param args
	 */
	public static void main(String[] args) {

		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		parse_input(Variables);									//interprets command line args.
		
		new CurrentVersion(LB);
		LB.Version("SNP_Query", "$Revision: 3615 $");
		
		PSQLroutines psqlr = new PSQLroutines(LB, psql_file, db_name);
		Generic_SNP_Iterator gsi = new Generic_SNP_Iterator(LB, format, input_file);
		ArrayList<SNP> VSNP = new ArrayList<SNP>();
		while (gsi.hasNext()) {
			SNP s = gsi.next();
			VSNP.add(s);
		}	
		String results = null;
		results = psqlr.search_SNPs(VSNP);
		
		LB.notice(results);
		psqlr.close();
		LB.close();
	}

}