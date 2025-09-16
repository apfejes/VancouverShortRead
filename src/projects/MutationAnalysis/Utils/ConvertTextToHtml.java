package src.projects.MutationAnalysis.Utils;

import java.io.IOException;
import java.util.ArrayList;
import java.util.HashMap;


import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.HTMLOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.Utilities.Utils;

/**
 * converts a text file into an html.
 * @author alirezak
 * @version 1.0
 *
 */
public class ConvertTextToHtml {

	private static final String TAB_STRING = "        ";
	private static String outPath;
	private static String inputPath;
	private static Log_Buffer LB;

	private ConvertTextToHtml(){}
	
	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_IN_PATH	[ParseInput.FIELD_NAME]);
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
		inputPath = 					pi.get(ParseInput.PARAM_IN_PATH	[ParseInput.FIELD_NAME]);
	}

	public static void convertToHtml(Log_Buffer lob, String input, String output){
		LB = lob;
		FileIn in = new FileIn (LB, input, "", false);
		String [] line = null;
		HTMLOut html = new HTMLOut(LB, output + ".html");

		html.head_no_wrap();
		String fname = Utils.getFileName(input);
		String path = Utils.getFilePath(input);
		String [] ss = fname.split("_");
		fname = ss[2];
		for (int jj = 3; jj<ss.length; jj++){
			fname += "_" + ss[jj];
		}
		//int j = fname.lastIndexOf('.');
		String imgFile = path + fname;
		/*
		if (j >= 0){
			imgFile = path + fname.subSequence(0, j ) ;
		} else {
			imgFile = path + fname;
		}
		*/
		if (Utils.fileExists(imgFile + ".svg")){
			LB.debug("file exists " + imgFile);	
		} else {
			LB.debug("file does not exists " + imgFile + ".svg");
		}
		if (!Utils.fileExists(imgFile + ".png") && Utils.fileExists(imgFile + ".svg") ){
			LB.debug("convert " + imgFile + ".svg " + imgFile + ".png");
			//convert svg to png			
			try {
				Runtime.getRuntime().exec("convert " + imgFile + ".svg " + imgFile + ".png");
				long time = System.currentTimeMillis();
				while (!Utils.fileExists(imgFile + ".png")){
					if (System.currentTimeMillis() - time > 1000 * 10){
						break;
					}
				}
			} catch (IOException e) {
				LB.error("failed to execute convert to png command");
			}
		}
		imgFile += ".png";
		if (!Utils.fileExists(imgFile)){
			LB.debug("png file does not exist");
		} else {
			LB.debug("png file " + imgFile);
			String url = "file://" + imgFile; 
			html.image(url, "SNV Distribution");
		}
		StringBuffer sb = new StringBuffer ();
		sb.append("<PRE>");
		while ((line = in.get_next())!= null){
			line[0] = line[0].replace("\t", TAB_STRING);
			//rowData.add("<PRE> " + line[0] + " </PRE>"); 			rowProp.add("NOWRAP");
			sb.append(line[0]);
			sb.append("<br>");
		}
		sb.append("</PRE>");
		html.p(sb.toString());
		html.close();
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
		Utils.creatDirectory(outPath);
		for (String file:Utils.getFilesInDir(inputPath)){
			if (file.startsWith("SOMATIC_")){
				LB.debug("converting " + inputPath + "/" + file);
				convertToHtml(LB, inputPath + "/" + file, outPath + "/" + file);
			}
		}
		LB.close();
	}
}
