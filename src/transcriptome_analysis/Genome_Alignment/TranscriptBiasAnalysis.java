package src.transcriptome_analysis.Genome_Alignment;

import java.io.BufferedWriter;
import java.io.FileWriter;
import java.io.IOException;

import java.util.HashMap;
import java.util.Iterator;
import java.util.List;

import org.ensembl.datamodel.Location;
import org.ensembl.datamodel.Transcript;

import src.lib.Chromosome;
import src.lib.CommandLine;
import src.lib.Constants;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.Histogram;
import src.lib.IterableIterator;
import src.lib.ReducedAlignedReads;
import src.lib.Utilities;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.Error_handling.DoesNotMatchException;
import src.lib.Error_handling.OverflowException;
import src.lib.analysisTools.Transcript_Bias;
import src.lib.ioInterfaces.FastaIterator;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.ioInterfaces.SAMIterator;
import src.lib.objects.AlignedRead;

// ESCA-JAVA0100:
/**
 * @version $Revision: 3430 $
 * @author 
 */
public class TranscriptBiasAnalysis {
	/* current state for Transcriptome processor*/
	private static Ensembl Const;
	private static Chromosome Chr;
	private static int current_chromosome;
	private static Log_Buffer LB = null;

	/* Histogram size */
	private static final int HIST_BINS = 140;
	private static final int HIST_START = -20;
	private static final int HIST_WIDTH = 120;
	
	/* whole genome stats*/
	private static int[] Bias_start;
	private static int[] Bias_end; 
	private static Histogram Bias_overall;

	/* input variables*/
	private static String elandfile_path;
	private static String input_file;
	private static String output_path;
	private static String input_species;
	private static String input_chr;
	private static String conf_file;
	private static String name;
	private static String aligner;
	private static String prepend;
	private static boolean summaryMode;

	
	// ESCA-JAVA0076:	/* Hardcoded variables */
	private static int MIN_QUAL = 20;
	
	private TranscriptBiasAnalysis() {}

	/**
	 * Processing command line arguments for program.
	 * 
	 * @param Variables
	 *            Command line arguments: input path, output path, Species,
	 *            Chromosome(s), min snp percent, min snp observed.
	 */
	private static void parse_input(HashMap<String, String> Variables) {

		if (Variables == null) {
			usage();
		}

		assert (Variables != null);

		if (Variables.containsKey("help")) {
			usage();
		}

		
		/* Do bootstrap calls here */
		if (Variables.containsKey("name")) {		
			CommandLine.test_parameter_count(LB, "name", Variables.get("name"), 1);
			name =Variables.get("name");
		} else {
			LB.notice("file names must be supplied with -name flag");
			usage();
		}
		
		if (Variables.containsKey("output")) {
			CommandLine.test_parameter_count(LB, "output", Variables.get("output"), 1);
			output_path = Variables.get("output");
			if (!output_path.endsWith(System.getProperty("file.separator"))) {
				output_path = output_path.concat(System.getProperty("file.separator"));
			}
			LB.notice("Log File: " + output_path + name  + ".log");
			LB.addLogFile(output_path + name  + ".log");
		} else {
			LB.error("An output directory must be supplied with the -output flag");
			usage();
		}
		
		/* end bootstrap  - print out results of bootstrapped variables*/ 
		LB.notice(" * Output directory  : " + output_path);		
		LB.notice(" * Name              : " + name);
		
		
		if (Variables.containsKey("force32")) {
			CommandLine.test_parameter_count(LB, "force32", Variables.get("force32"), 0);
			Chromosome.set_force32(true);
			LB.notice(" * Filter Duplicates : On");
		} else {
			Chromosome.set_force32(false);
			LB.notice(" * Filter Duplicates : Off");
		}

		if (Variables.containsKey("conf")) {
			CommandLine.test_parameter_count(LB, "conf", Variables.get("conf"), 1);
			conf_file = Variables.get("conf");
			LB.notice(" * Config file       : " + conf_file);
		} else {
			LB.error("Must specify config file with the -conf flag");
			usage();
		}

		if (Variables.containsKey("chr")) {
			CommandLine.test_parameter_count_min(LB, "chr", Variables.get("chr"), 1);
			input_chr = Variables.get("chr");
			LB.notice(" * Chromosome in use : " + input_chr);
		} else {
			LB.error("chomosome must be supplied with -chr flag");
			usage();
		}

		if (Variables.containsKey("species")) {
			CommandLine.test_parameter_count(LB, "species", Variables.get("species"), 1);
			input_species = Variables.get("species");
			LB.notice(" * Input Species     : " + input_species);
		} else {
			LB.error("input species must be supplied with -input flag");
			usage();
		}

		if (Variables.containsKey("input_file")) {
			CommandLine.test_parameter_count(LB, "input_file", Variables.get("input_file"), 1);
			input_file = Variables.get("input_file");
			LB.notice(" * Input file        : " + input_file);
			if (Variables.containsKey("input")) {
				LB.warning("Ignoring -input flag.  Redundant with -input_file flag.");
			}
		} else if (Variables.containsKey("input_dir")) {
			CommandLine.test_parameter_count(LB, "input_dir", Variables.get("input_dir"), 1);
			elandfile_path = Variables.get("input");
			if (!elandfile_path.endsWith(System.getProperty("file.separator"))) {
				elandfile_path = elandfile_path.concat(System.getProperty("file.separator"));
			}
			LB.notice(" * Input directory   : " + elandfile_path);
		} else { 
			LB.error("An input file must be supplied with the -input_file flag or a directory with the -input_dir flag" );
			usage();
		}
				
		if (Variables.containsKey("aligner")) {		
			CommandLine.test_parameter_count_min(LB, "aligner", Variables.get("aligner"), 1);
			aligner = Variables.get("aligner");
			LB.notice(" * Input aligner     : " + aligner);
		} else {
			LB.error("aligner must be supplied with -aligner flag");
			usage();
		}
		
		if (Variables.containsKey("prepend")) {
			CommandLine.test_parameter_count(LB, "prepend", Variables.get("prepend"), 1);
			prepend = Variables.get("prepend");
			LB.notice(" * Chr name prepend  : " + Variables.get("prepend"));
		} else {
			prepend = "";
			LB.notice(" * Chr name prepend  : none");
		}
		
		if (Variables.containsKey("summaryMode")) {
			CommandLine.test_parameter_count(LB, "summaryMode", Variables.get("summaryMode"), 0);
			summaryMode = true;
			LB.notice(" * Summary Mode      : On");
		} else {
			summaryMode = false;
			LB.notice(" * Summary Mode      : Off");
		}

		Variables.remove("input_file"); //remove standard ht entries. 
		Variables.remove("input_dir"); //remove standard ht entries.
		Variables.remove("output"); //Then process whatever is left with a warning:
		Variables.remove("species");
		Variables.remove("chr");
		Variables.remove("min_alt");
		Variables.remove("min_obs");
		Variables.remove("force32");
		Variables.remove("conf");
		Variables.remove("name");
		Variables.remove("prepend");
		Variables.remove("aligner");
		Variables.remove("summaryMode");

		Iterator<String> keys = Variables.keySet().iterator();
		if (keys.hasNext()) {
			LB.error("Could not process the following flags:");
			for (String k : new IterableIterator<String>(keys)) {
				LB.error("  " + k);
			}
			LB.die();
		}
	}

	private static void usage() {
		LB.notice("This program requires six parameters:");
		LB.notice(" -input   | <String> | provide the full path to the eland files.");
		LB.notice(" -output  | <String> | provide a valid path for the output.");
		LB.notice(" -species | <String> | Provide a Species handled in the conf file");
		LB.notice(" -chr     | <String> | Indicate which chromosome to run, or \"A\" for all.");
		LB.notice(" -min_alt | <Float>  | Indicate the minimum fraction for calling a snp (eg 0.5");
		LB.notice(" -min_obs | <Int>    | Indicate the minimum coverage that must be observed to call. (eg 4)");
		LB.notice(" -force32 |          | use to force the maximum read length to be 32 bases.");
		LB.notice(" -conf    | <String> | The location of the configuration file to use.");
		LB.die();
	}

	

	private static void write_whole_transcript_bias() {
		BufferedWriter bias_file = null;
		int bias_width = Constants.BIAS_PERCENT / 2;
		try {
			bias_file = new BufferedWriter(new FileWriter(output_path
					+ "Transcriptome.bias"));
			bias_file.write("Start Bias:\n");
			for (int N = 0; N < Bias_start.length; N++) {
				bias_file.write((N - bias_width) + " " + Bias_start[N] + "\n");
			}
			bias_file.write("End Bias:" + "\n");
			for (int N = 0; N < Bias_end.length; N++) {
				bias_file.write((N - bias_width) + " " + Bias_end[N] + "\n");
			}
			bias_file.write("Overall Bias:" + "\n");
			Bias_overall.print_bins(bias_file);
			bias_file.close();
		} catch (IOException io) {
			LB.error("Can't write bias files");
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}

	}

	/**
	 * Main function for processing Transcriptome data.
	 * 
	 * @param args
	 */
	public static void main(String[] args) {

		/* bootstrap log file parameter: */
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
		parse_input(Variables); //interprets command line args.

		new CurrentVersion(LB);
		LB.Version("Transcript Bias Analysis", "$Revision: 3430 $");
		
		Const = Ensembl.init(LB, input_species, conf_file, input_chr);
		
		if (aligner.equalsIgnoreCase(Constants.FILE_TYPE_ELAND)) {
			
			for (current_chromosome = 0; current_chromosome < Const.get_number_of_chromosomes(); current_chromosome++) {
				LB.notice("*** Begin Processing Chromosome " + Const.get_chromosome(current_chromosome));
				LB.notice("Creating Chromosome.");
				Chr = new_chr_from_fasta_file(Const, current_chromosome, 0, prepend);
				String elandfile = elandfile_path + Const.get_chr_filename(current_chromosome) + ".part.eland.gz";
				ReducedAlignedReads.LoadElandReads(LB, elandfile, Chr, Const, current_chromosome);
				
				stuff();
				
				Chr.destroy();
				Chr = null;
			} 														// end chromosome
		} else if (aligner.startsWith("sam") || aligner.equals("bam")){
			sam_Process();
		}
		
		
		
		
		LB.close();
	}

	
	
	/**
	 * 
	 * @param Const
	 * @param current_chr
	 * @param prepend
	 * @param min_base_qual
	 * @return
	 */
	private static Chromosome new_chr_from_fasta_file(Ensembl Const,
			int current_chr, int min_base_qual, String prepend) {
		FastaIterator fi = new FastaIterator(LB, Const.getFastaFilename(current_chr));
		String[] rrr = fi.next();
		fi.close();
		return new Chromosome(LB, name, rrr[1], prepend + Const.get_chr_filename(current_chr), min_base_qual);
	}
	
	
	/**
	 * 
	 * @param filename
	 * @param chrname
	 * @param min_base_qual
	 * @return
	 */
	private static Chromosome new_chr_from_fasta_file (String filename, String chrname, int min_base_qual) {
		FastaIterator fi = new FastaIterator(LB, filename);
		String[] rrr = fi.next();
		fi.close();
		return new Chromosome(LB, name, rrr[1], chrname, min_base_qual);
	}
	
	
	private static int sam_Process(){
		int number_of_added_reads=0;
		SAMIterator sam_it =new SAMIterator(LB,"source", input_file, 0, MIN_QUAL, SAMIterator.ALLOWS_SPLIT_READ);
		String last_chromosome="";
		String Chromosome_name = "";
		IterableIterator<AlignedRead> i_sam_it = new IterableIterator<AlignedRead>(sam_it);
		for (AlignedRead alnrd : i_sam_it) {
			if (!last_chromosome.equals(alnrd.get_chromosome())) {				
				current_chromosome = Const.index_chromosomes(Utilities.translate_Current_Chromosome(last_chromosome));
				if (current_chromosome >= 0) {	
					
					stuff();
					
					Chr.destroy();
					Chr = null;
				}
				Chromosome_name = Utilities.translate_Current_Chromosome(alnrd.get_chromosome());
				if (Const.index_chromosomes(Chromosome_name) >=0) {
					LB.notice("Retrieving canonical sequence for chromosome: " + Chromosome_name);	
					String ffile = Const.getFastaFilename(Chromosome_name, prepend);
					Chr = new_chr_from_fasta_file(ffile, Chromosome_name, 0);	
				}
			}
			try {
				if (Chr != null) {
					Chr.addSimpleAlignedReadBaseCount(alnrd.toSimpleAlignedRead(), 1);
					number_of_added_reads++;
				}
			} catch (DoesNotMatchException dnme) {
				LB.warning("Failed to Parse Sam Read: " + dnme.getMessage());
				LB.warning(alnrd.toString());
			} catch (OverflowException oe) {
				LB.warning(oe.getMessage());
				LB.warning(alnrd.toString());
			}
			last_chromosome = alnrd.get_chromosome();
		}
		return number_of_added_reads;
	}
	
	
	
	private static void stuff() {
		LB.notice("Fetching Exon Locations...                                            ");
		Location loc = new Location("chromosome", Const.get_chromosome(current_chromosome));
		List<Transcript> list = Ensembl.get_transcripts(loc);
		LB.notice("Done");
		if (!summaryMode) {
			Bias_start = new int[Constants.BIAS_PERCENT];
			Bias_end = new int[Constants.BIAS_PERCENT];
			Bias_overall = new Histogram(LB, HIST_BINS, -HIST_START, HIST_WIDTH, false);
			Transcript_Bias.check_bias(LB, Const, Chr, list, Bias_overall,
					Bias_start, Bias_end, current_chromosome, output_path,
						HIST_BINS, HIST_START, HIST_WIDTH);
		} else {
			Transcript_Bias.summary_bias_file(LB, Const, Chr, list,	current_chromosome, output_path);
		}
		if (!summaryMode) {
			if (Const.get_number_of_chromosomes() > 1) {
				LB.notice("Writing Complete Transcriptome files...                               ");
				write_whole_transcript_bias();
				LB.notice("Done");
			}
		} // end chromosome

	}
	
	
	
}
