package src.projects.MutationAnalysis.Utils;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.VariationDButils;
import src.projects.VariationDatabase.objects.LibraryInfo;

/**
 * for a given protocol and cancer type, outputs the list of libraries of cancer_type and protocol along with their matched libraries
 * @author alirezak
 * @version 1.0
 *
 */
public class FindMatchingLibraries {
	private FindMatchingLibraries(){}
	
	private static final boolean CANCER_ONLY = true;
	private static final boolean TRANSCRIPTOME_ONLY = true;

	private static String psqlFile;
	private static String confFile;
	private static String outFile;
	private static String protocol;
	private static String cancerType;
	
	private static Log_Buffer LB;
	private static PSQLutils psqlu;

	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_OUT_FILE 	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_PROTOCOL [ParseInput.FIELD_NAME]);
			//to print the comparative snp frequency bars for input cancer types in the graphical report 
			add(ParseInput.PARAM_CANCER_TYPE [ParseInput.FIELD_NAME]); 
		}
	};

	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{		
		}
	};

	

	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psqlFile 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		confFile =  					pi.get(ParseInput.PARAM_CONF 	[ParseInput.FIELD_NAME]);
		outFile = 					pi.get(ParseInput.PARAM_OUT_FILE	[ParseInput.FIELD_NAME]);
		cancerType = pi.get(ParseInput.PARAM_CANCER_TYPE [ParseInput.FIELD_NAME]);
		protocol = pi.get(ParseInput.PARAM_PROTOCOL [ParseInput.FIELD_NAME]);
	}

	public static void main(String [] args) {

		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Finding Common Somatic Variations", "$Revision: 1.0 $");
		HashMap<String, String> Variables = null;
		try {
			Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		parse_input(Variables);		//interprets command line args.
		assert(Variables != null);

		Ensembl.init(LB, "human", confFile, "A");
		psqlu = new PSQLutils(LB, psqlFile, "SNP_Database_hg18");
		VariationDButils.init(LB, psqlu);

		HashSet<String> targetLibs = VariationDButils.getLibrariesByProtocolAndCancerType(protocol, cancerType);
		
		FileOut out = new FileOut (LB, outFile, false);
		
		for (String lib:targetLibs){
			out.write(lib+"\t");
			
			for (String matched :VariationDButils.getMatchingLibraries(lib)){
				LibraryInfo li = VariationDButils.getLibraryRecord(matched);
				if (CANCER_ONLY){
					if (TRANSCRIPTOME_ONLY) {
						if (li.getProtocol().toLowerCase().contains("transcr")){
							out.write(li.toString());
						}
					} else {
						out.write(li.toString() +"\t");
					}
				}
			}
			out.writeln("");
			
		}
		out.close();
		
		LB.close();
		psqlu.close();

	}
}
