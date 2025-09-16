package src.projects.VariationDatabase.Util;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Histogram;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;

/**
 * Obsolete Script for separating out Cancer/noncancer annotations from post-processing.
 * @author afejes
 * @version $Revision: 2928 $
 */
public class Test_annotation_cnc_postprocess {

	private Test_annotation_cnc_postprocess() {}
	
	
	private static Log_Buffer LB = null;
	private static String file = null;
	
	
	private static void parse_input(HashMap<String, String> Variables) {
		if (Variables == null) {
			usage();
		}
		assert (Variables != null);

		if (Variables.containsKey("file")) {
			CommandLine.test_parameter_count(LB, "file", Variables.get("file"), 1);
			file = Variables.get("file");
			LB.notice(" * PSQL conf file    : " + file);
		} else {
			LB.error("Must specify file to process with -file");
			usage();
		}

		Variables.remove("file");

		Iterator<String> keys = Variables.keySet().iterator();
		if (keys.hasNext()) {
			LB.error("Could not process the following flags:");
			for (String k : new IterableIterator<String>(keys)) {
				LB.error("  * " + k);
			}
			LB.die();
		}
	}
	
	
	private static void usage() {
		LB.notice("This program requires the following parameters:");
		LB.notice("-file");
		LB.die();
	}
	
	
	/**
	 * @param args
	 */
	// ESCA-JAVA0076:
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Test - Annotation Cancer/NonCancer postprocess", "$Revision: 2928 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}

		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		BufferedReader br = null;
		
		try {
			br = new BufferedReader(new FileReader(file));
		} catch (FileNotFoundException e) {
			LB.error("Can't find file " + file);
			LB.die();
		}
		
		assert (br != null);
		
		int count_both_zero = 0;
		int count_canc_zero = 0;
		int count_norm_zero = 0;
		
		Histogram H_cancer = new Histogram(LB, 100, 0, 100, false);
		Histogram H_normal = new Histogram(LB, 800, 0, 800, false);
		Histogram H_ratio_cn = new Histogram(LB, 100, 0, 100, false);
		Histogram H_ratio_nc = new Histogram(LB, 100, 0, 100, false);
		
		Histogram H_cancer_n = new Histogram(LB, 100, 0, 100f, false);
		Histogram H_normal_n = new Histogram(LB, 100, 0, 100f, false);
		
		Histogram H_diff = new Histogram(LB, 200, -100, 100, false);

		String line = null;
		int linecount = 0;
		
		
		try {
			while ((line = br.readLine()) != null) {
				linecount++;	
				
				if ((linecount % 1000000) == 0 ) {
					LB.notice(linecount /1000000 + " million records processed");
				}
				String[] elements = line.split("\t");
				
				if (elements.length < 3) {
					LB.notice("Finished processeing with an incomplete line on line number: " + linecount);
					break;
				}
				
				int cancer = Integer.valueOf(elements[1]);
				int normal = Integer.valueOf(elements[2]);
				float cancer_n = (float)cancer/0.81f ;		//81 libraries, as a percent
				float normal_n = (float)normal/9.06f;		//906 libraries, as a percent
				
				if (normal_n > 100) {
					LB.debug(elements[0] + "\t" + normal + "\t" + normal_n);
				}
				
				float diff = cancer_n - normal_n;			
				if (diff < -100) {
					LB.debug(cancer_n + " - " +  normal_n + " = " + diff);
				}
				
				H_diff.bin_value(diff);
				
				float ratio_nc = -1;
				float ratio_cn = -1;
				if (normal != 0) { 
					ratio_nc = normal_n/cancer_n;
					ratio_cn = cancer_n/normal_n;
				} 
				if (cancer == 0) {
					count_canc_zero += 1;
				} else {
					H_cancer.bin_value(cancer);
					H_cancer_n.bin_value(cancer_n);
				}
				if (normal == 0) {
					count_norm_zero += 1;
				} else {
					H_normal.bin_value(normal);
					H_normal_n.bin_value(normal_n);
				}
				
				if (normal == 0 && cancer == 0) {
					count_both_zero +=1 ;
				}
				
				if (ratio_nc >= 0) {
					H_ratio_nc.bin_value(ratio_nc);
					H_ratio_cn.bin_value(ratio_cn);
				}
				
				
			}
		} catch (IOException e) {
			LB.error(e.getMessage());
			//e.printStackTrace();
		}
		
		LB.notice("count_both_zero = " + count_both_zero);
		LB.notice("count_canc_zero = " + count_canc_zero );
		LB.notice("count_norm_zero = " + count_norm_zero );
		
		H_cancer.print_bins("/home/afejes/temp/histogram_cancer.txt");
		H_normal.print_bins("/home/afejes/temp/histogram_normal.txt");
		H_ratio_nc.print_bins("/home/afejes/temp/histogram_ratio_cn.txt");
		H_ratio_cn.print_bins("/home/afejes/temp/histogram_ratio_nc.txt");
		H_cancer_n.print_bins("/home/afejes/temp/histogram_cancer_n.txt");
		H_normal_n.print_bins("/home/afejes/temp/histogram_normal_n.txt");
		H_diff.print_bins("/home/afejes/temp/histogram_diff.txt");
		LB.close();
	}

}
