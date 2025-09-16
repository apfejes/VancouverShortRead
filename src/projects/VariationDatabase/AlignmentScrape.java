package src.projects.VariationDatabase;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;
import java.util.NoSuchElementException;
import java.util.Vector;

import src.lib.Chromosome;
import src.lib.CommandLine;
import src.lib.Constants;
import src.lib.ConstantsFile;
import src.lib.CurrentVersion;
import src.lib.Histogram;
import src.lib.IterableIterator;
import src.lib.ReducedAlignedReads;
import src.lib.Utilities;

import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.Error_handling.DoesNotMatchException;
import src.lib.Error_handling.OverflowException;

import src.lib.analysisTools.Exon_Junction_Map;

import src.lib.ioInterfaces.FastaIterator;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.ioInterfaces.MAQmapIterator;

import src.lib.objects.AlignedRead;
import src.lib.objects.MAQRyanMap;
import src.lib.objects.SNP;
import src.lib.objects.SimpleAlignedRead;
import src.projects.VariationDatabase.libs.CommentFile;
import src.projects.VariationDatabase.libs.PSQL_SNP_insert;

/**
 * @version $Revision: 3428 $
 * @author 
 */
// ESCA-JAVA0100:
public class AlignmentScrape {	
	private static final int JUNCTION_HALF_WIDTH_36 = 35;
	private static final String JUNCTION_READ_NAME_36 = "all_junctions.36.version2";
	private static final int JUNCTION_HALF_WIDTH_42 = 41;
	private static final String JUNCTION_READ_NAME_42 = "all_junctions.42.version2";	
	private static final int JUNCTION_HALF_WIDTH_50 = 49;
	private static final String JUNCTION_READ_NAME_50 = "all_junctions.50.version2";
	
	private static final int SNPS_CHUNK = 50000;
	
	private static int JUNCTION_HALF_WIDTH;
	private static String JUNCTION_READ_NAME;
	
	/*current state for Transcriptome processor*/
	private static ConstantsFile cf;
	private static Chromosome Chr;
	private static int current_chromosome;
	
	/*state for junctions*/
	private static boolean junctions;

	 /*input variables*/
	private static String aligned_file_path;
	private static String input_file;
	private static String output_path;
	private static String input_species;
	private static String input_chr;
	private static float min_percent;
	private static int min_observed;
	private static String conf_file;
	private static String psql_file;
	private static String db_name;
	private static String aligner;
	private static String aligner_ver;
	private static String name;
	private static String junction_map;
	private static String prepend;
	private static String comment_file;
	private static String keywords;
	private static int maq_read_size;
	private static int junctionsize;
	private static int min_aln_quality;
	private static int min_base_quality;
	private static boolean transcript_profile;
	
	/*for transcript bias*/
	private static final int HIST_BINS = 140;
	private static final int HIST_START = -20;
	private static final int HIST_WIDTH = 120;
	static final int end_bias_size = 100;
	
	private static boolean cancer;
	private static String contact;
	private static String protocol;
	private static String platform;
	private static int readlength;
	private static boolean cell_line;
	private static String reference;
	private static String seq_type;
	
	
	static int[] Bias_start;
	static int[] Bias_end;
	static Histogram Bias_overall;
	
	
	/*run statistics*/
	static int reads_used = 0;
	static HashMap<String, Integer> map_transcript_exon;
	
	private AlignmentScrape() {}
	
	private static Log_Buffer LB = null;
	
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
			LB.error("An output directory must be supplied with the -output flag" );
			usage();
		}	
		
		/* end bootstrap  - print out results of bootstrapped variables*/ 
		LB.notice(" * Output directory  : " + output_path);		
		LB.notice(" * Name              : " + name);
				
		if (Variables.containsKey("aligner")) {		
			CommandLine.test_parameter_count_min(LB, "aligner", Variables.get("aligner"), 1);
			aligner = Variables.get("aligner");
			LB.notice(" * Input aligner     : " + aligner);
		} else {
			LB.error("aligner must be supplied with -aligner flag");
			usage();
		}

		if (Variables.containsKey("aligner_ver")) {		
			CommandLine.test_parameter_count_min(LB, "aligner_ver", Variables.get("aligner_ver"), 1);
			aligner_ver = Variables.get("aligner_ver");
			LB.notice(" * aligner version   : " + aligner_ver);
		} else {
			LB.error("aligner version must be supplied with -aligner_ver flag");
			usage();
		}
		
		if (Variables.containsKey("min_alt")) {
			CommandLine.test_parameter_count(LB, "min_alt", Variables.get("min_alt"), 1);
			min_percent = Float.parseFloat(Variables.get("min_alt"));
			if (min_percent >1 || min_percent < 0) {
				LB.error("Min_alt value must be in the range of zero to one.");
				LB.die();
			}
		} else { 
			LB.error("Must specify minimum alternative base percent for SNP positions with the -min_alt flag");
			usage();
		}
		LB.notice(" * Min. change fract : " + min_percent);
		
		if (Variables.containsKey("min_obs")) {
			CommandLine.test_parameter_count(LB, "min_obs", Variables.get("min_obs"), 1);
			min_observed = Integer.parseInt(Variables.get("min_obs"));
		} else { 
			LB.error("Must specify minimum observed base count for SNP positions with the -min_obs flag");
			usage();
		}
		LB.notice(" * Minimum coverage  : " + min_observed);

		if (Variables.containsKey("conf")) {
			CommandLine.test_parameter_count(LB, "conf", Variables.get("conf"), 1);
			conf_file = Variables.get("conf");
			LB.notice(" * Config file       : " + conf_file);
		} else {
			LB.error("Must specify config file with the -conf flag");
			usage();
		}
		
		if (Variables.containsKey("psql")) {
			CommandLine.test_parameter_count(LB, "psql", Variables.get("psql"), 1);
			psql_file = Variables.get("psql");
			LB.notice(" * PSQL conf file    : " + psql_file);
		} else {
			LB.error("Must specify psql connection configuration file with the -psql flag");
			usage();
		}
		
		if (Variables.containsKey("db_name")) {
			CommandLine.test_parameter_count(LB, "db_name", Variables.get("db_name"), 1);
			db_name = Variables.get("db_name");
			LB.notice(" * PSQL Database name: " + db_name);
		} else {
			LB.error("Must specify psql database name with the -db_name flag");
			usage();
		}
		
		if (Variables.containsKey("junctionmap")) {		
			if (!aligner.equalsIgnoreCase(Constants.FILE_TYPE_MAQ)) { 
				LB.error("The -junctionmap parameter may only be used with -aligner maq");
				LB.die();
			}
			CommandLine.test_parameter_count(LB, "junctionmap", Variables.get("junctionmap"), 1);
			junction_map = Variables.get("junctionmap");
			junctions = true;
			LB.notice(" * Junction map file : " + junction_map);
		} else {
			junctions = false;
			LB.notice(" * Junctions         : Skipped");
		}

		if (Variables.containsKey("junctionsize")) {		
			if (!junctions) { 
				LB.error("the -junctionsize parameter may only be used if the -junctionmap parameter is used.");
				LB.die();
			}
			CommandLine.test_parameter_count(LB, "junctionsize", Variables.get("junctionsize"), 1);
			junctionsize = Integer.valueOf(Variables.get("junctionsize"));
			LB.notice(" * Map junction size : " + junctionsize);
			if (junctionsize == 36) {
				JUNCTION_HALF_WIDTH = JUNCTION_HALF_WIDTH_36;
				JUNCTION_READ_NAME = JUNCTION_READ_NAME_36;
			} else if (junctionsize == 42) {
				JUNCTION_HALF_WIDTH = JUNCTION_HALF_WIDTH_42;
				JUNCTION_READ_NAME = JUNCTION_READ_NAME_42;
			} else if (junctionsize == 50) {
				JUNCTION_HALF_WIDTH = JUNCTION_HALF_WIDTH_50;
				JUNCTION_READ_NAME = JUNCTION_READ_NAME_50;
			} else {
				LB.notice("Supported junction sizes are : 36, 42 and 50.  Specified junction size of " +
						junctionsize + " is not currently available.");
				LB.die();
			}
		} else {
			if (junctions) { 
				LB.error("Must specify junction size with the -junctionsize flag, if junctions are in use");
				usage();
			}
		}
		
		if (Variables.containsKey("override_mapname")) {
			CommandLine.test_parameter_count(LB, "override_mapname", Variables.get("override_mapname"), 1);
			JUNCTION_READ_NAME = Variables.get("override_mapname");
		}		
		
		if (Variables.containsKey("maq_read_size")) {
			if (!aligner.equals("maq")) {
				LB.notice("-maq_read_size only used for maq aligner");
				usage();
			}
			CommandLine.test_parameter_count(LB, "maq_read_size", Variables.get("maq_read_size"), 1);
			maq_read_size = Integer.valueOf(Variables.get("maq_read_size"));
			LB.notice(" * Maq read size     : " + maq_read_size);
		} else {
			LB.error("Must specify list of size of the maq reads with the -maq_read_size flag."
					+ " Use 64 for maq 0.6.x use 128 for maq 0.7+");
			usage();
		}

		if (Variables.containsKey("min_aln_quality")) {
			if (!aligner.equals("maq")) {
				LB.notice("-min_aln_quality only used for maq aligner");
				usage();
			}
			CommandLine.test_parameter_count(LB, "min_aln_quality", Variables.get("min_aln_quality"), 1);
			min_aln_quality = Integer.valueOf(Variables.get("min_aln_quality"));
			LB.notice(" * Min aln quality   : " + min_aln_quality);
		} else {
			min_aln_quality = 0;
		}

		if (Variables.containsKey("min_base_quality")) {
			if (!aligner.equals("maq")) {
				LB.notice("-min_base_quality only used for maq aligner");
				usage();
			}
			CommandLine.test_parameter_count(LB, "min_base_quality", Variables.get("min_base_quality"), 1);
			min_base_quality = Integer.valueOf(Variables.get("min_base_quality"));
			LB.notice(" * Min base quality  : " + min_base_quality);
		} else {
			min_base_quality = 0;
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
			input_species =Variables.get("species");
			LB.notice(" * Input Species     : " + input_species);
		} else {
			LB.error("input species must be supplied with -species flag");
			usage();
		}
		
		if (Variables.containsKey("prepend")) {
			CommandLine.test_parameter_count(LB, "prepend", Variables.get("prepend"), 1);
			prepend = Variables.get("prepend");
			LB.notice(" * Chr name prepend  : " + prepend);
		} else {
			prepend = "";
			LB.notice(" * Chr name prepend  : none");
		}

		if (Variables.containsKey("contact")) {
			CommandLine.test_parameter_count(LB, "contact", Variables.get("contact"), 1);
			contact= Variables.get("contact");
			LB.notice(" * Contact           : " + contact);
		} else {
			contact= "";
			LB.notice(" * Contact           : none");
		}

		if (Variables.containsKey("protocol")) {
			CommandLine.test_parameter_count(LB, "protocol", Variables.get("protocol"), 1);
			protocol= Variables.get("protocol");
			LB.notice(" * Protocol used     : " + protocol);
		} else {
			protocol= "";
			LB.notice(" * Protocol used     : none");
		}
		
		if (Variables.containsKey("platform")) {
			CommandLine.test_parameter_count(LB, "platform", Variables.get("platform"), 1);
			platform= Variables.get("platform");
			LB.notice(" * Platform used     : " + platform);
		} else {
			LB.error("Must specify platform used with -platform flag: Illumina, SOLID, 454");
			usage();
		}
		
		if (Variables.containsKey("readlength")) {
			CommandLine.test_parameter_count(LB, "readlength", Variables.get("readlength"), 1);
			readlength= Integer.valueOf(Variables.get("readlength"));
			LB.notice(" * Read length       : " + readlength);
		} else {
			readlength= 0;
			LB.notice(" * Read length       : none");
		}

		if (Variables.containsKey("reference")) {
			CommandLine.test_parameter_count(LB, "reference", Variables.get("reference"), 1);
			reference= Variables.get("reference");
			LB.notice(" * Reference name    : " + reference);
		} else {
			reference= "";
			LB.notice(" * Reference name    : none");
		}
		
		if (Variables.containsKey("cell_line")) {
			CommandLine.test_parameter_count(LB, "cell_line", Variables.get("cancer"), 1);
			String c = Variables.get("cell_line");
			if (c.equalsIgnoreCase("true")) {
				cell_line = true;
			} else if (c.equalsIgnoreCase("false")) {
				cell_line = false;
			} else {
				LB.error("Unrecognized parameter for -cell_line flag: must be set to true or false");
				usage();
			}
		} else {
			LB.error("The -cell_line must be used to set the cell_line variable, use '-cell_line true' or '-cell_line false'");
			usage();
		}
		LB.notice(" * Set as Cell Line  : " + cell_line);		
		
		if (Variables.containsKey("seq_type")) {
			CommandLine.test_parameter_count(LB, "seq_type", Variables.get("seq_type"), 1);
			seq_type= Variables.get("seq_type");
			LB.notice(" * Sequencing type   : " + seq_type);
		} else {
			seq_type= "";
			LB.notice(" * Sequencing type   : none");
		}
		
		if (Variables.containsKey("input_file")) {
			CommandLine.test_parameter_count(LB, "input_file", Variables.get("input_file"), 1);
			input_file = Variables.get("input_file");
			LB.notice(" * Input file        : " + input_file);
			if (Variables.containsKey("input")) {
				LB.warning("Ignoring -input flag.  Redundant with -input_file flag.");
			}
		} else if (Variables.containsKey("input")) {
			CommandLine.test_parameter_count(LB, "input", Variables.get("input"), 1);
			aligned_file_path = Variables.get("input");
			if (!aligned_file_path.endsWith(System.getProperty("file.separator"))) {
				aligned_file_path = aligned_file_path.concat(System.getProperty("file.separator"));
			}
			LB.notice(" * Input directory   : " + aligned_file_path);
		} else { 
			LB.error("An input file must be supplied with the -input_file flag or a directory with the -input flag" );
			usage();
		}
		
		if (Variables.containsKey("comment_file")) {
			CommandLine.test_parameter_count(LB, "comment_file", Variables.get("comment_file"), 1);
			comment_file = Variables.get("comment_file");
			LB.notice(" * Comment File      : " + comment_file);
		} else {
			comment_file = "";
			LB.notice(" * Comment File      : none");
		}

		/*remove standard ht entries. Then process whatever is left with a warning:*/
		Variables.remove("input_file");
		Variables.remove("input");
		Variables.remove("output");
		Variables.remove("species");
		Variables.remove("chr");
		Variables.remove("conf");
		Variables.remove("psql");
		Variables.remove("db_name");
		Variables.remove("name");
		Variables.remove("min_alt");
		Variables.remove("min_obs");
		Variables.remove("aligner");
		Variables.remove("aligner_ver");
		Variables.remove("junctionmap");
		Variables.remove("junctionsize");
		Variables.remove("maq_read_size");
		Variables.remove("min_aln_quality");
		Variables.remove("min_base_quality");
		Variables.remove("transcript_profile");
		Variables.remove("override_mapname");
		Variables.remove("prepend");
		Variables.remove("platform");
		Variables.remove("comment_file");

		Variables.remove("cancer");
		Variables.remove("contact");
		Variables.remove("protocol");
		Variables.remove("readlength");
		Variables.remove("cell_type");
		Variables.remove("reference");
		Variables.remove("seq_type");
		
		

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
		LB.notice("This list needs to be updated");
		LB.die();
	}




	/**
	 * 
	 * @param cf
	 * @param current_chr
	 * @param prepend
	 * @param min_base_qual
	 * @return
	 */
	private static Chromosome new_chr_from_fasta_file(ConstantsFile cf,
			int current_chr, int min_base_qual, String prepend) {
		FastaIterator fi = new FastaIterator(LB, cf.getFastaFilename(current_chr));
		String[] rrr = fi.next();
		fi.close();
		return new Chromosome(LB, name, rrr[1], prepend + cf.get_chr_filename(current_chr), min_base_qual);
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
	
	
	

	private static int add_spanned_reads_to_chr(Vector<SimpleAlignedRead> mapped_junctions, String last_chromosome) {
		int number_of_mapped_reads = 0;
		for (SimpleAlignedRead x : mapped_junctions) {
			if (last_chromosome.equals(x.get_chr())) {
				try {
					Chr.addSimpleAlignedReadBaseCount(x, 1);
					number_of_mapped_reads++;
				} catch (DoesNotMatchException dnme) {
					LB.warning("Failed to Parse Eland Read: " + dnme.getMessage());
					LB.warning(x.toString());
				} catch (OverflowException oe) {
					LB.warning(oe.getMessage());
					LB.warning(x.toString());
				}	
			}	
		}
		return number_of_mapped_reads;
	}
	
	
	
	/**
	 * 
	 * @param a		The arrayList
	 * @param i		The start position (inclusive)
	 * @param j		The end position (exclusive)
	 * @return		An ArrayList representing the subset of the original arraylist 
	 */
	private static ArrayList<SNP> sublist(ArrayList<SNP> a, int i, int j ) {
		ArrayList<SNP> r = new ArrayList<SNP>(j-i);
		for (int q = i; q < j && q < a.size(); q++) {
			r.add(a.get(q));
		}
		return r;
	}
	
	

	private static int Maq_process() {
		int number_of_added_reads = 0;
		MAQRyanMap[] all_junctions = null;
		
		PSQL_SNP_insert psqlsi = new PSQL_SNP_insert(LB, psql_file, db_name);

		if (junctions) {
			LB.notice("Reading in Ryan's junction to genome mappings");
			all_junctions = Exon_Junction_Map.get_all_junctions_map(LB, junction_map);
		}
		LB.notice("First Pass - getting chromosome names");
		LB.notice("input_file : " + input_file);
		MAQmapIterator m = new MAQmapIterator(LB, "mapfile", input_file, min_aln_quality, maq_read_size, 0); //create maq iterator
		String[] chromosome_names = m.get_chromosomes();		// get list of chromosomes
		for (String c : chromosome_names) {						// print list of chromosomes
			LB.notice(c);
		}

		if (transcript_profile) {
			LB.notice("Setting up to process Transcript bias");
			Bias_start = new int[end_bias_size];
			Bias_end = new int[end_bias_size];
			Bias_overall = new Histogram(LB, HIST_BINS, HIST_START, HIST_WIDTH, false);
		}
		boolean first_pass_needed = false;
		Vector<SimpleAlignedRead> mapped_junctions = null; 
		if (junctions) {
			mapped_junctions = new Vector<SimpleAlignedRead>();
			if (junctions && !chromosome_names[0].trim().equals(JUNCTION_READ_NAME)) {
				first_pass_needed = true;
				LB.notice("Will process in two passes");
			} else {
				first_pass_needed = false; //don't need two passes.
				LB.notice("Will process in one pass only");
				
			}
		}

		if (first_pass_needed) {
			assert(mapped_junctions != null);
			LB.notice("first pass started");
			int count_processed = 0;
			int count_failed = 0;
			while (m.hasNext()) {
				AlignedRead x = null;
				try {
					x = m.next();
				} catch (NoSuchElementException nsee) {
					continue;
				}
				if (x.get_chromosome().equals(JUNCTION_READ_NAME)) {
					Vector<SimpleAlignedRead> tmp = Exon_Junction_Map.TranslateJunction(LB, x, all_junctions, JUNCTION_HALF_WIDTH);
					if (tmp != null) {
						mapped_junctions.addAll(tmp);
						count_processed++;
						number_of_added_reads++;
					} else {
						LB.notice("Skipped a junction - could not map it.");
						LB.notice("Sequence: " + x.get_sequence());
						count_failed++;
						continue;
					}
				}
			}
			LB.notice("first pass ended. " + count_processed + "reads processed and " + count_failed + " reads failed");
			m.close(false);
			LB.notice("creating maq map iterator.");
			m = new MAQmapIterator(LB, "mapfile", input_file, min_aln_quality, maq_read_size, 0); //recreate maq iterator
		}

		int nbLoop=0;
		String last_chromosome = "";
		String Chromosome_name = "";
		LB.notice("beginning to process aligned .map file.");
		while (m.hasNext()) {
			nbLoop++;
			
			
			AlignedRead x = null;
			try {
				//x = m.next().toSimpleAlignedRead();
				x = m.next();
			} catch (NoSuchElementException nsee) {
				continue;
			}
			
//			if (nbLoop % 100000 == 0) {
//				LB.debug("nbLoop : " + nbLoop + "\tchr : " + x.get_chromosome());
//			}
//			
			if (junctions) {
				assert(mapped_junctions != null);
				
				
				if (x.get_chromosome().equals(JUNCTION_READ_NAME)) {		//if it's a junction, break it up and translate
					Vector<SimpleAlignedRead> tmp = Exon_Junction_Map.TranslateJunction(LB, x, all_junctions, JUNCTION_HALF_WIDTH);
					if (tmp != null) {
						mapped_junctions.addAll(tmp);
						number_of_added_reads++;
					} else {
						/*LB.notice("Skipped a junction - could not map it.");*/
						/*LB.notice("Sequence: " + x.get_seq());
						LB.notice("Quality: " + x.get_prb_string());*/
						continue;
					}
				}
			}
			/*if (x.get_chr().equals(JUNCTION_READ_NAME)) {
				mapped_junctions.addAll(TranslateJunction(x, all_junctions));
				continue;
			}*/
			if (!last_chromosome.equals(x.get_chromosome())) {
				LB.notice("Moving to new chromosome");
				current_chromosome = cf.index_chromosomes(Utilities.translate_Current_Chromosome(last_chromosome));
				if (current_chromosome >= 0) {	
					if (junctions) {			//Add in reads from translated gaps. 					
						LB.notice("Adding in mapped Spanning reads");
						add_spanned_reads_to_chr(mapped_junctions, last_chromosome);
					}
					LB.notice("Looking for snps now.");

					ArrayList<SNP> VSNP = Chr.get_all_SNPs(min_percent, min_observed);
					int Start = 0;
					int End = SNPS_CHUNK;
					// ESCA-JAVA0049:  ingnore nesting.
					while (Start < VSNP.size()) {
						if (End > VSNP.size()) {
							End = VSNP.size();
						}
						
						ArrayList<SNP> sublist = sublist(VSNP, Start, End);
						psqlsi.insert_SNPs(sublist,
								min_aln_quality, min_base_quality,
								aligner, aligner_ver, "VSRAP",
								"$Revision: 3428 $", name,
								reference,
								readlength,
								0,
								cancer,
								input_file,
								contact,
								protocol,
								cell_line, 
								platform, 
								keywords);
						Start = End;
						End += SNPS_CHUNK;
					}
					
					
					
					Chr.destroy();
					Chr = null;
				}
				Chromosome_name = Utilities.translate_Current_Chromosome(x.get_chromosome());
				if (cf.index_chromosomes(Chromosome_name) >=0) {
					LB.notice("Retrieving canonical sequence for chromosome: " + Chromosome_name);	
					String ffile = cf.getFastaFilename(Chromosome_name, prepend);
					Chr = new_chr_from_fasta_file(ffile, Chromosome_name, min_base_quality);	
				}
			}
			try {
				if (Chr != null) {
					if (x.get_identity() == 130 && x.get_maq_indel_len() != 0) {
						Chr.addGappedRawBaseCount(x, 1, false);
					} else {
						Chr.addSimpleAlignedReadBaseCount(x.toSimpleAlignedRead(), 1);
					}
					number_of_added_reads++;
				}
			} catch (DoesNotMatchException dnme) {
				LB.warning("Failed to Parse Maq Read: " + dnme.getMessage());
				LB.warning(x.toString());
			} catch (OverflowException oe) {
				LB.warning(oe.getMessage());
				LB.warning(x.toString());
			}

			last_chromosome = x.get_chromosome();
		}
		
		LB.notice("Final chromosome");
		if (Chr != null) {
			current_chromosome = cf.index_chromosomes(Utilities.translate_Current_Chromosome(last_chromosome));
			if (current_chromosome >= 0) {	
				if (junctions) {
					LB.notice("Adding in mapped Spanning reads");
					number_of_added_reads += add_spanned_reads_to_chr(mapped_junctions, last_chromosome);
				}
				LB.notice("Looking for snps now.");
				
				ArrayList<SNP> VSNP = Chr.get_all_SNPs(min_percent, min_observed);
				psqlsi.insert_SNPs(VSNP, 
						min_aln_quality, min_base_quality,
						aligner, aligner_ver, "VSRAP",
						"$Revision: 3428 $", name,
						reference,
						readlength,
						0,
						cancer,
						input_file,
						contact,
						protocol,
						cell_line, 
						platform, 
						keywords);
				Chr.destroy();
				Chr = null;
			}
		}
		return number_of_added_reads;
	}
	
	
	private static void Eland_process() {
		PSQL_SNP_insert psql_snp = new PSQL_SNP_insert(LB, psql_file, db_name);
		if (transcript_profile) {
			LB.notice("Setting up to process Transcript bias");
			Bias_start = new int[end_bias_size];
			Bias_end = new int[end_bias_size];
			Bias_overall = new Histogram(LB, HIST_BINS, HIST_START, HIST_WIDTH, false);
		}
		for (current_chromosome = 0; current_chromosome < cf.get_number_of_chromosomes(); current_chromosome++) {
			LB.notice("*** Begin Processing Chromosome " + cf.get_chromosome(current_chromosome));
			LB.notice("Creating Chromosome.");
			Chr = new_chr_from_fasta_file(cf, current_chromosome, min_base_quality, prepend);
			String elandfile = aligned_file_path + cf.get_chr_filename(current_chromosome) + ".part.eland.gz";
			reads_used += ReducedAlignedReads.LoadElandReads(LB, elandfile, Chr, cf, current_chromosome);

			ArrayList<SNP> VSNP = Chr.get_all_SNPs(min_percent, min_observed);
			
			psql_snp.insert_SNPs(VSNP, 
						min_aln_quality, min_base_quality,
						aligner, aligner_ver, "VSRAP",
						"$Revision: 3428 $", name,
						reference,
						readlength,
						0,
						cancer,
						input_file,
						contact,
						protocol,
						cell_line, 
						platform, 
						keywords);
		
			Chr.destroy();
			Chr = null;
		} 														// end chromosome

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
		new CurrentVersion(LB);
		LB.Version("AlignmentScrape", "$Revision: 3428 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		
		cf = ConstantsFile.init(LB, input_species, conf_file, input_chr);
		
		CommentFile comf = new CommentFile(LB, comment_file);
		keywords = comf.readfile();
		comf.close();
		
		if (aligner.equalsIgnoreCase(Constants.FILE_TYPE_ELAND)) {
			Eland_process();
		} else if (aligner.equals("maq")) {
			reads_used = Maq_process();
		} else {
			LB.error("Aligner can't currently be handled  by this script.");	
		}
		
		
		cf.destroy();
		map_transcript_exon = null;		
		LB.notice ("Statistics:");
		LB.notice ("Total sequence reads used:" + reads_used);
		LB.close();
	}

}