package src.projects.AnnotationDatabase.libs;

import java.util.ArrayList;
import java.util.HashMap;



import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Triplet;
import src.projects.Utilities.Utils;


/**
 * Creates Regulatory Potential regions based on the RegPotential7x track in the USCS. 
 * It uses the algorithm explained in http://www.nature.com/nature/journal/v471/n7339/extref/nature09837-s1.pdf .
 * @author alirezak
 * @version 1.0
 */
public class RegPotentialProcess {

	private static final int WINDOW = 100;
	private RegPotentialProcess(){};
	
	private static String inputPath;
	private static String outPath;
	private static Log_Buffer LB;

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

	
	private static void processFile(String input, String output){
		LB.notice("processing " + input);
		
		/*
		 * 	variableStep chrom=chr10
			52289   0.0
			52290   0.0

		 */
		FileIn in = new FileIn (LB, input, "\\s+", true);
		FileOut out = new FileOut(LB, output, false);
		String [] line = null;
		ArrayList <Float> strip = new ArrayList <Float> ();
		int lastStrip = 0;
		int stripStart = 0;
		boolean first = true;
		int maxLen = -1;
		while ((line = in.get_next())!=null){
			if (line[0].startsWith("variableStep")){
				continue;
			}

			int i = Integer.valueOf(line[0]);
			if (first){
				lastStrip = i-1;
				stripStart = i;
				first = false;
			}
			if (i % 100000 == 0){
				LB.debug("at " + i);
			}
			if (i != lastStrip + 1){
				// a new strip starts
				
				if (strip.size() != 0 ){
					//processing the last strip
					for (Triplet<Integer, Integer, Float> region : processStrip(strip)){ //returns continues regions with non-zero smoothen score.
						out.writeln((region.get_first() + stripStart ) + "\t" + (region.get_second() + stripStart ) + "\t" + region.get_third());
						maxLen = Utils.max2(maxLen, region.get_second() - region.get_first());
					}
					strip.clear();
				}
				lastStrip = stripStart = i;
				continue;
			}
			float score = Float.valueOf(line[1]);
			strip.add(score);
			lastStrip = i;
		}
		LB.debug("longest region :" + maxLen);
		LB.debug("done");
		out.close();
	}
	/**
	 * creates Regulatory Potential regions based on the RegPotential7x track in the USCS. 
	 * It uses the algorithm explained in http://www.nature.com/nature/journal/v471/n7339/extref/nature09837-s1.pdf .
	 */

	@SuppressWarnings("unused")
	private static void processDir(){
		for (String file:Utils.getFilesInDir(inputPath)){
			if (!file.startsWith("chr")){
				continue;
			}
			processFile(inputPath + "/" + file, outPath + "/" + file + ".pr");
		}
	}
	
	private static ArrayList <Float> smoothing(ArrayList<Float> strip){
		ArrayList <Float> smooth = new ArrayList <Float> ();
		float curSum = 0;
		int i=0;
		int bandSize = 0;
		for (i=0; i<Utils.min2(WINDOW, strip.size()); i++, bandSize ++){
			curSum += strip.get(i);
			
		}

		for (int k=0; k<Utils.min2(Math.ceil(WINDOW/2.0), strip.size()); k++){
			smooth.add(curSum / bandSize);
		}
		int j = 0;
		//smoothing
		for (; i<strip.size(); i++, j++){
			curSum = curSum - strip.get(j) + strip.get(i);
			smooth.add(curSum / bandSize);
		}
		int s = smooth.size();
		for (int k=0; k<strip.size() - s; k++){
			smooth.add(curSum / bandSize);
		}

		return smooth;
	}
	/**
	 * returns continues regions with non-zero smoothen score, based on the algorithm in http://www.nature.com/nature/journal/v471/n7339/extref/nature09837-s1.pdf
	 * each region represented by start, end, and average score. 
	 * it first smoothes the  
	 * @param strip
	 * @return
	 */
	private static ArrayList <Triplet<Integer, Integer, Float>>  processStrip(ArrayList<Float> strip) {

		ArrayList <Float> smooth = smoothing(strip);
		ArrayList <Triplet<Integer, Integer, Float>> regions = new ArrayList <Triplet<Integer, Integer, Float>> ();
		int start = 0;
		boolean inRegion = false;
		float sum = 0;
		int i=0;
		for (;i<smooth.size(); i++){
			if (smooth.get(i) <= 0){
				if (inRegion){
					regions.add(new Triplet <Integer, Integer, Float> (start, i -1, sum/(i-start)));
				}
				inRegion = false;
				
			} else {
				if (!inRegion){
					inRegion = true;
					start = i;
					sum = 0;
				}
				sum += smooth.get(i);
			}
		}
		//adding the last region
		if (inRegion){
			regions.add(new Triplet <Integer, Integer, Float> (start, i -1, sum/(i-start)));
		}
		smooth.clear();
		return regions;
	}

	public static void main(String [] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		HashMap<String, String> Variables = null;
		try {
			Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		parse_input(Variables);		//interprets command line args.
		assert(Variables != null);
		//processDir(); //to process multiple files in a directory.
		processFile(inputPath, outPath);
		LB.close();
	}
}
