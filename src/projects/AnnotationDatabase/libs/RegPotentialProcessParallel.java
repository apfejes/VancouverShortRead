package src.projects.AnnotationDatabase.libs;

import java.io.IOException;
import java.util.ArrayList;
import java.util.HashMap;


import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.Utilities.Utils;

/**
 * A script for running the RegPotentialProcess across cluster nodes.
 * @author alirezak
 * @version 1.0
 */

public class RegPotentialProcessParallel {
	private static String inputPath;
	private static String outPath;
	private static Log_Buffer LB;
	private RegPotentialProcessParallel(){} 
	private static final String QSUB_COMMAND = "qsub -l mem_free=4G -l mem_token=4G -b y ";
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_IN_PATH [ParseInput.FIELD_NAME]);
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
		outPath	= 					pi.get(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
		inputPath	= 				pi.get(ParseInput.PARAM_IN_PATH	[ParseInput.FIELD_NAME]);

	}


	public static void main(String [] args){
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

		process(inputPath, outPath);
		LB.close();
	}

	private static void  process(String inPut, String outPut){


		String CMD_PREFIX = "time /gsc/software/linux-x86_64/jdk1.6.0_18/bin/java  " +
		" -cp .:/home/alirezak/workspace/Vancouver_Package/classes/:" +
		"/home/alirezak/workspace/GSCshortREADS/lib/mysql-connector-java-5.1.6-bin.jar:" +
		"/home/alirezak/workspace/GSCshortREADS/lib/sam-1.43.jar:" +
		"/home/alirezak/workspace/GSCshortREADS/lib/ensj-39.2.jar:" +
		"/home/alirezak/workspace/GSCshortREADS/lib/postgresql-8.4-701.jdbc4.jar " +
		" projects/AnnotationDatabase/libs/RegPotentialProcess " ;


		for (String file:Utils.getFilesInDir(inputPath)){
			if (!file.startsWith("chr")){
				continue;
			}

			String qsubParam = " -o " + outPut + "/" + file + ".out" +  " -e " + outPut + "/" + file + ".error";
			String cmd = CMD_PREFIX + " -input_path " + inPut + "/" + file + " -out_path " + outPut +"/" + file + ".pr" ;
			cmd = QSUB_COMMAND + qsubParam + " " + cmd;
			LB.debug("PROCESSING " + inPut + "/" + file);

			try {
				Runtime.getRuntime().exec(cmd);
			} catch (IOException e) {
				LB.error("failed to execute " + cmd);
			}

		}
	}
}
