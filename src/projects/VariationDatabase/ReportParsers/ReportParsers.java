package src.projects.VariationDatabase.ReportParsers;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.Iterator;
import java.util.List;
import java.util.Set;

import org.ensembl.datamodel.Gene;
import org.ensembl.datamodel.Location;

import src.lib.CommandLine;
import src.lib.Constants;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.IterableIterator;
import src.lib.Utilities;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.Graphics.SVGWriter;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;
import src.lib.objects.Tuple;
import src.projects.VariationDatabase.libs.IndelsByID;
import src.projects.VariationDatabase.libs.IndelsInRegion;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.SNPsInRegion;
import src.projects.VariationDatabase.objects.EnsemblMaps;
import src.projects.VariationDatabase.objects.SNPRecord;




/**
 * Report Parsers is a class that parses input from various other reports
 * (expresson) and the Variation/Indel database creating SVG images representing
 * the possible transcripts for a visual analysis.
 * 
 * Filtering will be added to only produce images of genes of interest.
 * @version $Revision: 3613 $
 * @author afejes
 */
//ESCA-JAVA0100:
//ESCA-JAVA0136: ignore too many procedures in this class.
public class ReportParsers {

	private ReportParsers() {}
	
	private static String conf_file;
	private static String psql_file;
	private static String db_name;
	private static String output_path;
	private static String input_path;
	private static String[] samples;
	private static String[] controls;
	private static String[] controls_genome;
	private static String[] samples_genome;
	private static boolean sampledb;
	
	
	/*private static String[] samples        = {"HS1623", "HS1745", "HS1804", "HS1849", 
			   								"HS1634", "HS1744", "HS1805", "HS2116" };
	private static String[] controls        = {"HS1850", "HS2004", "HS2005", "HS2006" };
	private static String[] samples_genome = {"HS2306", "HS2307", "HS2315", "HS2172" };
	private static String[] controls_genome = {"HS2173", "HS2174", "HS2175", "HS2176" };*/
	/*private static String input_path = "/projects/afejes/DC/Transcriptomes/";*/

	private static int min_cov;
	private static int min_obs_normal;
	private static int min_obs_cancer;
	private static float min_percent;
	private static boolean drop_negative_quality;

	
	private static Log_Buffer LB = null;

	private static final String COMP_HET_PARAM = "comphet";
	
	private static final int MARGIN = 25;
	private static final int MARGIN_TOP = 100;
	private static final int PAGE_WIDTH = 1300;
	private static final int FIGURE_WIDTH = PAGE_WIDTH -100;
	private static final int SPACING_MODEL_TO_DATA = 20;
	private static final int POSITION_FONT_SIZE = 6;
	private static final int FONT_SIZE_LABEL = 10;
	private static final int FONT_SIZE_INDEX = 8;
	private static final int HORIZ_SPACING = 100;
	private static final int TRANSCRIPT_HEIGHT = 5;
	private static final int EXON_LABEL_INDENT_X = 5;
	private static final int EXON_LABEL_INDENT_Y = 5;
	private static final int COL_SAT = 255;
	private static final int COL_HALF = 127;
	private static final int COL_TRANSC_SHADE = 70;
	private static final int COL_GUIDE = 99;
	private static final int DB_OPACITY_MAX_LIB = 100;
	private static final int GUIDE_HALF_WIDTH = 20;
	private static final int INTER_TRANSCRIPT_SPACE = 20;
	private static final int INDEX_HEADER_SPACE = 25;
	private static final int INDEX_LINE_SPACE = 10;
	private static final int INDEX_INDENT_SPACE = 10;
	private static final int MINOR_TEXT_SPACE = 10;
	
	private static final int MIN_TAGS_PER_GENE = 10;
	private static final float HET_CUTOFF = 0.8f;
	
	private static final String SEPARATOR = "_";
	
	private static final float FLOAT_ONE_HALF = 0.5f;
	private static final int PERCENT = 100;
	private static final float MIN_OPACITY = 0.1f;
	private static final int PRINT_FREQUENCY = 100;
	
	/* Models for various types of feature */
	private static boolean compHet = false;				//use to turn on compHet testing
	@SuppressWarnings("unused")
	private static boolean compHetFather = false;	
	@SuppressWarnings("unused")
	private static boolean compHetMother = false;
	private static ArrayList<String> compHetValues = new ArrayList<String>(); 
	
	
	
	
	
	private static void parse_input(HashMap<String, String> Variables) {
		if (Variables == null) {
			usage();
		}
		assert (Variables != null);

		if (Variables.containsKey("help")) {
			usage();
		}
		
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
			LB.notice(" * PSQL database name: " + db_name);
		} else {
			LB.error("Must specify psql database name with the -db_name flag");
			usage();
		}
		
		if (Variables.containsKey("output_path")) {
			CommandLine.test_parameter_count(LB, "output_path", Variables.get("output_path"), 1);
			output_path = Variables.get("output_path");
			LB.notice(" * Output path       : " + output_path);
		} else {
			LB.error("Must specify output path with the -output_path flag");
			usage();
		}
	
		if (Variables.containsKey("input_path")) {
			CommandLine.test_parameter_count(LB, "input_path", Variables.get("input_path"), 1);
			input_path = Variables.get("input_path");
			LB.notice(" * Input path        : " + input_path);
		} else {
			LB.error("Must specify input path with the -input_path flag");
			usage();
		}
		
		if (Variables.containsKey("min_obs_cancer")) {
			CommandLine.test_parameter_count(LB, "min_obs_cancer", Variables.get("min_obs_cancer"), 1);
			min_obs_cancer = Integer.valueOf(Variables.get("min_obs_cancer"));
			LB.notice(" * Min. obs. cancer  : " + min_obs_cancer);
		} else {
			min_obs_cancer= 0;
		}
		
		if (Variables.containsKey("min_obs_normal")) {
			CommandLine.test_parameter_count(LB, "min_obs_normal", Variables.get("min_obs_normal"), 1);
			min_obs_normal = Integer.valueOf(Variables.get("min_obs_normal"));
			LB.notice(" * Min. obs. normal  : " + min_obs_normal);
		} else {
			min_obs_normal= 0;
		}
		
		if (Variables.containsKey("min_cov")) {
			CommandLine.test_parameter_count(LB, "min_cov", Variables.get("min_cov"), 1);
			min_cov = Integer.valueOf(Variables.get("min_cov"));
			LB.notice(" * Min. coverage     : " + min_cov);
		} else {
			min_cov = 0;
		}
		
		
		if (Variables.containsKey("min_percent")) {
			CommandLine.test_parameter_count(LB, "min_percent", Variables.get("min_percent"), 1);
			min_percent= Float.valueOf(Variables.get("min_percent"));
			LB.notice(" * Min. Percentage   : " + min_percent);
		} else {
			min_percent = 0;
		}
		
		if (Variables.containsKey("override_quality")) {
			CommandLine.test_parameter_count(LB, "override_quality", Variables.get("override_quality"), 0);
			drop_negative_quality = false;
			LB.notice(" * -ve q. flag reads : Using.");
		} else {
			drop_negative_quality = true;				//default to dropping -1 quality reads.
			LB.notice(" * -ve q. flag reads : Ignoring");
		}
		
		if (Variables.containsKey("sampledb")) {
			CommandLine.test_parameter_count(LB, "sampledb", Variables.get("sampledb"), 0);
			sampledb = true;
			LB.notice(" * external sampledb : yes");
		} else {
			sampledb = false;
			LB.notice(" * external sampledb : no");
		}

		if (Variables.containsKey("samples")) {
			samples = Variables.get("samples").split(",");
			if (samples.length == 0) {
				LB.error("-samples flag must be followed by a list of libraries from which snps are investigated");
				LB.die();
			}
		} else {
			LB.error("Must specify library name(s) with the -samples flag");
			usage();
		}
		
		if (Variables.containsKey("controls")) {
			controls = Variables.get("controls").split(",");
		} else {
			LB.warning("No controls in use.  setting controls to null");
		}
		
		if (Variables.containsKey("controls_genome")) {
			controls_genome = Variables.get("controls_genome").split(",");
		} 
		
		if (Variables.containsKey("samples_genome")) {
			samples_genome = Variables.get("samples_genome").split(",");
		}
		
		if (Variables.containsKey(COMP_HET_PARAM)) {
			compHet = true;
			LB.notice(" * Compound Heterozygous check Enabled.");
		}else{
			compHet = false;
		}
		
		
		

		Variables.remove("conf");
		Variables.remove("psql");
		Variables.remove("output_path");
		Variables.remove("input_path");
		Variables.remove("samples");
		Variables.remove("controls");
		Variables.remove("samples_genome");
		Variables.remove("controls_genome");
		Variables.remove("min_obs_normal");
		Variables.remove("min_obs_cancer");
		Variables.remove("min_percent");
		Variables.remove("override_quality");
		Variables.remove("db_name");
		Variables.remove("sampledb");
		Variables.remove(COMP_HET_PARAM);
		
		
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
		LB.notice("-conf");
		LB.notice("-psql");
		LB.notice("-output_path");
		LB.notice("-input_path");
		LB.notice("-samples");
		LB.notice("-controls");
		LB.notice("This program accepts the following parameters:");
		LB.notice("-min_obs_normal");
		LB.notice("-min_obs_cancer");
		LB.notice("-min_percent");
		LB.notice("-override_quality");
		LB.notice("-sampledb");
		LB.die();
	}
	
	private static String[] concat(String[] a, String[] b) {
		String[] C = new String[a.length + b.length];
		System.arraycopy(a, 0, C, 0, a.length);
		System.arraycopy(b, 0, C, a.length, b.length);
		return C;
	}
	
	
	
	private static boolean isWritable(HashMap<String, int[]> sum_exon_tags, ArrayList<String> transcr, int datasets) {
		for (String trans : transcr) {
			int[] tags = sum_exon_tags.get(trans);
			for (int i=0; i < datasets; i++) {
				if (tags[i] > MIN_TAGS_PER_GENE) {				//min tags per gene to call it.
					return true;
				}
			}
		} 
		return false;
	}
	
	
	
	
	
	@SuppressWarnings("unused")
	private static boolean distrSame(HashMap<String, int[]> sum_exon_tags, ArrayList<String> transcr) {
		double samples_avg = 0;
		double normals_avg = 0;
		for (String trans : transcr) {
			int[] tags = sum_exon_tags.get(trans);		 
			for (int i=0; i < samples.length; i++) {
				samples_avg += Math.log10(tags[i]);
			}
			for (int i= samples.length; i < controls.length; i++) {
				normals_avg += Math.log10(tags[i]);
			}
		} 
		samples_avg /= samples.length;
		normals_avg /= controls.length;
		
		if (samples_avg < 0) { samples_avg = 0; }
		if (normals_avg < 0) { normals_avg = 0; }
		
		double s2_samples = 0;
		double s2_normals = 0;
		for (String trans : transcr) {
			int[] tags = sum_exon_tags.get(trans);
			for (int i=0; i < samples.length; i++) {
				s2_samples += (Math.log10(tags[i]) - samples_avg) * (Math.log10(tags[i]) - samples_avg);
			}
			for (int i= samples.length; i < controls.length; i++) {
				s2_normals += (Math.log10(tags[i]) - normals_avg) * (Math.log10(tags[i]) - normals_avg);
			}
		}
		s2_samples /= samples.length;
		s2_normals /= controls.length;
		
		
		double t = samples_avg - normals_avg;
		double V1 = (s2_samples/samples.length);
		double V2 = (s2_normals/controls.length);
		t /= Math.sqrt(V1 + V2);
		double temp = (V1 + V2);
		temp *= temp; //square it
		temp /= (((V1 * V1)/(samples.length - 1)) + ((V2 * V2)/(controls.length - 1)));
		int df = (int)Math.floor(temp);
		
		
		LB.debug("t = " + t  + " and df = " + df);
		
		
		
		
		return false;
		
		
		
	}
	
	
	
	@SuppressWarnings("static-access")
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Report Parser", "$Revision: 3613 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);										//interprets command line args.
		assert(Variables != null);
		
		Ensembl ens = Ensembl.init(LB, "human", conf_file, "A");// build the Ensembl interface
		EnsemblMaps map = new EnsemblMaps(LB, ens);
		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		SNPsInRegion sir = new SNPsInRegion(LB, psqlu, ens, psql_file, sampledb);
		IndelsByID idbi = new IndelsByID(psqlu);
		IndelsInRegion.setPSQLutils(psqlu);
		
		//int total_db_libs = sir.get_max_snpid();
		
		String[] all = samples;
		int samples_length = samples.length;
		int controls_length = 0;
		int samples_genome_length = 0;
		int controls_genome_length = 0;
		
		if (controls != null) {
			all = concat(all, controls);
			controls_length = controls.length;
		}
		if (samples_genome != null) {
			all = concat(all, samples_genome);
			samples_genome_length = samples_genome.length;
		}
		if (controls_genome != null) {
			all = concat(all, controls_genome);
			controls_genome_length = controls_genome.length; 
		}
		
		int all_length = samples_length + controls_length + samples_genome_length + controls_genome_length;
		
		HashMap<String, Integer> samples_list = new HashMap<String, Integer>(); 
		
		int[] library_ids = new int[all.length];
		
		
		HashMap<String, float[]> exon_coverage = new HashMap<String, float[]>(); 
		HashMap<String, float[]> exon_avg_dep = new HashMap<String, float[]>();
		HashMap<String, int[]> exon_tags = new HashMap<String, int[]>();
		HashMap<String, int[]> sum_transcr_tags = new HashMap<String, int[]>();
		HashMap<String, int[]> sum_exon_tags = new HashMap<String, int[]>();
		//HashMap<String, String> gene_to_chr = new HashMap<String, String>();
		
		for (int s = 0; s < all_length; s++) {
			
			LB.notice("Processing Library " + all[s] + "...");
			samples_list.put(all[s], s);
			library_ids[s] = psqlu.get_library_id(all[s]);
			if (!input_path.endsWith(System.getProperty("file.separator"))) {
				input_path = input_path.concat(System.getProperty("file.separator"));
			}
			for (int current_chromosome = 0; current_chromosome < ens.get_number_of_chromosomes(); current_chromosome++) {
				String chr_name = ens.get_chr_filename(current_chromosome);
				String file = input_path + all[s] + System.getProperty("file.separator") + chr_name + ".exons";
				FileIn fi = new FileIn(LB, file, "\t", true);

				int count = 0;
				while (true) {
					String[] line = fi.get_next();
					count+= 1;
					//LB.debug("line # = " + count);
					if (line == null) {
						break;
					} 
					// ESCA-JAVA0049: ignoring depth for now.
					if (line[1].endsWith("-exons")) {
						String key = chr_name + SEPARATOR + line[1].substring(0, line[1].length()-("-exons".length()));
						int[] temp = null;
						if (sum_exon_tags.containsKey(key))	{
							temp = sum_exon_tags.get(key);
						} else {
							temp = new int[all_length];
						}
						temp[s] = Integer.valueOf(line[2]);
						sum_exon_tags.put(key, temp);
						//gene_to_chr.put(key, Const.get_chr_filename(current_chromosome));
					} else if (line[1].endsWith("-trans")) {
						String key = chr_name + SEPARATOR + line[1].substring(0, line[1].length()-("-trans".length()));
						int[] temp = null;
						if (sum_transcr_tags.containsKey(key)) {
							temp = sum_transcr_tags.get(key);
						} else {
							temp = new int[all_length];
						}
						temp[s] = Integer.valueOf(line[2]);
						sum_transcr_tags.put(key, temp);
					} else {
						String key = chr_name + SEPARATOR + line[1];
						int[] temp1 = null;
						float[] temp2 = null;
						float[] temp3 = null;
						if (exon_tags.containsKey(key)) {
							temp1 = exon_tags.get(key);
							temp2 = exon_avg_dep.get(key);
							temp3 = exon_coverage.get(key);
						} else {
							temp1 = new int[all_length];
							temp2 = new float[all_length];
							temp3 = new float[all_length];
						}
						if (line[3].equals("N5")) {
							line[3] = "0.00";
						}
						if (line[4].equals("N5")) {
							line[4] = "0.00";
						}
						
						temp1[s] = Integer.valueOf(line[2]);
						temp2[s] = Float.valueOf(line[3]);
						temp3[s] = Float.valueOf(line[4]);
						
						exon_tags.put(key, temp1);
						exon_avg_dep.put(key, temp2);
						exon_coverage.put(key, temp3);
					}
				}
			}  //end of by chromosome.
		}
		
		
		
		Set<String> t = exon_tags.keySet();
		String[] t2 = t.toArray(new String[t.size()]);
		Arrays.sort(t2);
		
		
		HashMap<String, ArrayList<String>> transcr_map = new HashMap<String, ArrayList<String>>();
		HashMap<String, ArrayList<String>> gene_map = new HashMap<String, ArrayList<String>>();
		for (String x : t2) {	
			String transcr = get_transcr_name(x);
			if (!transcr_map.containsKey(transcr)) {
				transcr_map.put(transcr, new ArrayList<String>());
				String gene = get_gene_name(transcr);
				if (!gene_map.containsKey(gene)) {
					gene_map.put(gene, new ArrayList<String>());
				}
				gene_map.get(gene).add(transcr);
			}
			transcr_map.get(transcr).add(x);
		}

		t = gene_map.keySet();
		t2 = t.toArray(new String[t.size()]);
		Arrays.sort(t2);
		
		
		//LB.notice(t2.length + " size");
		
		
		int count = 0;
		int skipped = 0;
		
		FileOut cho = null;
		if (compHet) {
			cho = new FileOut(LB, output_path+"compoundHet.txt", false);
		}
		
		/* example override to test single chr_gene name
		 * t2 = new String[1];
		 * t2[0] = "11_CCDC153";
		 */
		
		for (String gene : t2) {
		/*	String gene_name = null;
			compHetFather = false;
			compHetMother = false;
			compHetValues.clear();
			
		*/	ArrayList<String> transcr = gene_map.get(gene);			//get exons:
			ArrayList<Tuple<Integer,Integer>> guide= create_guide(transcr, transcr_map);
			Tuple<String, String> name = split_chr_name(gene);
			/* Get information about gene */
			List<Gene> ens_g = Ensembl.get_genes(name.get_second());
			/*if (ens_g.size() > 1) {
				//LB.notice("Too many gene names returned for gene " + name.get_second());
				gene_name = name.get_second();
			} else if (ens_g.size() == 1) {
				Gene g = ens_g.get(0);
			//	LB.notice("Gene name is (gene found)   : " + g.getDisplayName() + "\t" 
		//				+ (g.getDescription() != null ? g.getDescription() : "" ));
				gene_name = g.getDisplayName();
			} else {
		//		LB.notice("Gene name is (no gene found): " + name.get_second());
				gene_name = name.get_second();
			}*/
			
			//should we write it?		
			if (!isWritable(sum_exon_tags, transcr, samples_length + controls_length)) {
				skipped +=1;
				continue;
			}	
			
		/*	LB.debug(gene);
			if (distrSame(sum_exon_tags, transcr)) {
				skipped +=1;
				continue;
			}*/
			
			
/*			boolean isInteresting = false;
			if distributions are the same, and there are no ns or * snps, then don't print. 
*/			
			
			SVGWriter s1 = new SVGWriter(LB, output_path + name.get_second() + ".svg");
			s1.create_header(PAGE_WIDTH, 140 + (transcr.size() * (120 + (all_length * 5))) + 200);
					
			int height = HORIZ_SPACING;
			int num_exons = guide.size();
			int exon_width = FIGURE_WIDTH/ (num_exons+2);
			int indent = exon_width/2 + MARGIN ;
			int gap = 0;
			if (num_exons > 1) {
				gap = exon_width / (num_exons -1);
			} 
			
			count += 1;			
			if (count % PRINT_FREQUENCY == 0 ) {
				LB.notice ( 
						Utilities.DecimalPoints(((float)(count + skipped)/30066) * Constants.PERCENT_100, 2) + "% completed.  " +
						count + " genes written, " + skipped + " genes skipped (" +
						Utilities.DecimalPoints(((float)(skipped)/(count+ skipped)) * Constants.PERCENT_100, 2) + "%)");
			}
			//write out the "guide"
			
			int total_length = 0;
			for (Tuple<Integer,Integer> p : guide) {
				total_length += p.get_second() - p.get_first();
			}

			/*starts in first field, width in second*/
			ArrayList<Tuple<Integer,Float>> starts = new ArrayList<Tuple<Integer,Float>>(); 
			
			s1.text(FIGURE_WIDTH + MARGIN, height, FONT_SIZE_LABEL, 0,0,0, "Merged");
			s1.line(MARGIN, height, 1175, height, 0,0,0, 4, 1);
			for (Tuple<Integer,Integer> p : guide) {
				float this_exon_width = ((float)(p.get_second() - p.get_first())/total_length) 
						* (FIGURE_WIDTH - ((2*MARGIN)+(2*exon_width)));
				s1.rect(indent, height-GUIDE_HALF_WIDTH, (int)this_exon_width,
						GUIDE_HALF_WIDTH*2, COL_GUIDE,COL_GUIDE,COL_GUIDE);
				s1.rotateON(SVGWriter.ROTATE_COUNTER_CLOCKWISE,indent + EXON_LABEL_INDENT_X,
						height-(GUIDE_HALF_WIDTH + EXON_LABEL_INDENT_Y)) ;
				s1.text(indent + EXON_LABEL_INDENT_X, height-(GUIDE_HALF_WIDTH + EXON_LABEL_INDENT_Y), POSITION_FONT_SIZE, 0,0,0, 
						String.valueOf(p.get_first()));
				s1.rotateOFF();
				s1.rotateON(SVGWriter.ROTATE_COUNTER_CLOCKWISE, indent + (int)this_exon_width,
						height-(GUIDE_HALF_WIDTH + EXON_LABEL_INDENT_Y)) ;
				s1.text(indent + (int)this_exon_width, height-(GUIDE_HALF_WIDTH + EXON_LABEL_INDENT_Y), POSITION_FONT_SIZE, 
						0,0,0, String.valueOf(p.get_second()));
				s1.rotateOFF();
				starts.add(new Tuple<Integer, Float>(indent, this_exon_width));
				indent += this_exon_width + gap;
			}			
			
			height += HORIZ_SPACING;
			
			/*Get all SNPS in this gene, using the guide to identify the region:*/
			ArrayList<SNPRecord> snps_in_region =  new ArrayList<SNPRecord>();
			for (Tuple<Integer,Integer> p : guide) {
				/* Get a list of SNP records in Region */
				snps_in_region.addAll(sir.get_snp_record_in_region(library_ids, name.get_first(), p.get_first(), 
						p.get_second(), drop_negative_quality));
			}

			
			
			for (String trans : transcr) {
				ArrayList<String> exons = transcr_map.get(trans);
				String transcr_name = split_chr_name(trans).get_second();				
				s1.line(MARGIN, height, FIGURE_WIDTH-MARGIN, height, 0,0,0, 4, 1);
				s1.text(FIGURE_WIDTH + MARGIN, height, FONT_SIZE_LABEL, 0,0,0, transcr_name);

				int t_height = 0;
				for (String ex : exons) {
					String[] r = ex.split("-");
					int start = Integer.valueOf(r[r.length-2]);
					int end = Integer.valueOf(r[r.length-1]);

					t_height = height + SPACING_MODEL_TO_DATA;
					
					Tuple<Integer,Float> d = get_indent_length(start, end, guide, starts); //indent and width
					s1.rect(d.get_first(), height - GUIDE_HALF_WIDTH, (int) (float) d
							.get_second(), GUIDE_HALF_WIDTH*2, COL_GUIDE, COL_GUIDE, COL_GUIDE);
					s1.rotateON(SVGWriter.ROTATE_COUNTER_CLOCKWISE, d.get_first()+EXON_LABEL_INDENT_X,
							height - (GUIDE_HALF_WIDTH + EXON_LABEL_INDENT_Y));
					s1.text(d.get_first()+EXON_LABEL_INDENT_X, height - (GUIDE_HALF_WIDTH + EXON_LABEL_INDENT_Y),
							POSITION_FONT_SIZE, 0, 0, 0, String.valueOf(start));
					s1.rotateOFF();
					s1.rotateON(SVGWriter.ROTATE_COUNTER_CLOCKWISE, d.get_first() + (int) (float) d.get_second(),
							height - (GUIDE_HALF_WIDTH + EXON_LABEL_INDENT_Y));
					s1.text(d.get_first() + (int) (float) d.get_second(),
							height - (GUIDE_HALF_WIDTH + EXON_LABEL_INDENT_Y), POSITION_FONT_SIZE, 0, 0, 0, 
							String.valueOf(end));
					s1.rotateOFF();
					
					//generate key:
					String key = trans + "-" + start + "-" + end;
					float[] ead = exon_avg_dep.get(key);
					float[] ec = exon_coverage.get(key);
				//	float a = average(ead);
					
					for (int z = 0; z < ead.length; z++) {
						t_height += TRANSCRIPT_HEIGHT;
						double line_ht = (5 * ec[z]/PERCENT);
						double color = Math.log10(ead[z]);
						
						if (color < 0) { continue; }
						if (color > 5) { color = 5; }
						
						if (line_ht < 0) { continue; }
						if (line_ht > 5) { line_ht = 5; }
												
						double col = (color/5);				//assume max 5 orders of magnitude.
						if (z < samples_length) {
							s1.rect(d.get_first(), (float)(t_height + 5-line_ht), (int)(float)d.get_second(),
									(float)line_ht,
									COL_SAT-(int)(col * COL_SAT),
									COL_SAT-(int)(col * COL_TRANSC_SHADE),
									COL_SAT-(int)(col * COL_SAT));
						} else if (z < samples_length + controls_length) {
							s1.rect(d.get_first(), (float)(t_height + 5-line_ht), (int)(float)d.get_second(),
									(float)line_ht,
									COL_SAT-(int)(col * COL_SAT),
									COL_SAT-(int)(col * COL_SAT),
									COL_SAT-(int)(col * COL_TRANSC_SHADE));
						} else if (z < samples_length + controls_length + samples_genome_length) {
							s1.rect(d.get_first(), (float)(t_height + 5-line_ht), (int)(float)d.get_second(),
									(float)line_ht,
									COL_SAT-(int)(col * COL_TRANSC_SHADE),
									COL_SAT-(int)(col * COL_TRANSC_SHADE),
									COL_SAT-(int)(col * COL_SAT));
						} else {
							s1.rect(d.get_first(), (float)(t_height + 5-line_ht), (int)(float)d.get_second(),
									(float)line_ht,
									COL_SAT-(int)(col * COL_SAT),
									COL_SAT-(int)(col * COL_TRANSC_SHADE),
									COL_SAT-(int)(col * COL_TRANSC_SHADE));
						}
					}
				}
				height = t_height + HORIZ_SPACING;				
			}

			@SuppressWarnings("unused")
			int direction = 0;
			if (ens_g.size() > 0) {
				Location lg = ens_g.get(0).getLocation();
				// ESCA-JAVA0174:
				direction = lg.getStrand();
			}
			
			
			/* Junction Snps */
			int processingHeight = (2*HORIZ_SPACING) + SPACING_MODEL_TO_DATA + TRANSCRIPT_HEIGHT;

			//TODO: Uncomment this section!
			
			
			/*			for (String trans : transcr) {
				ArrayList<String> exons = transcr_map.get(trans);
				for (String ex : exons) {
					String[] r = ex.split("-");
					int start = Integer.valueOf(r[r.length-2]);
					int end = Integer.valueOf(r[r.length-1]);
					Tuple<Integer,Float> d = get_indent_length(start, end, guide, starts);
					ArrayList<String> ssssnv = null;
					ArrayList<String> ssesnv = null;
					if (direction == 1) {
						ssssnv = sir.get_snps_no_annotations(library_ids, name.get_first(), start-2, 
								start+1, min_obs_normal, min_percent, drop_negative_quality);
						ssesnv = sir.get_snps_no_annotations(library_ids, name.get_first(), end-2, 
								end+2, min_obs_normal, min_percent, drop_negative_quality);
					} else if (direction == 2) {
						if (start > end) {
							LB.error("Start greater than end in exon!");
						}
						ssssnv = sir.get_snps_no_annotations(library_ids, name.get_first(), start-2 , 
								start+2, min_obs_normal, min_percent, drop_negative_quality);
						ssesnv = sir.get_snps_no_annotations(library_ids, name.get_first(), end-1 , 
								end+2, min_obs_normal, min_percent, drop_negative_quality);
					} else {
						ssssnv = sir.get_snps_no_annotations(library_ids, name.get_first(), start-2, 
								start+2, min_obs_normal, min_percent, drop_negative_quality);
						ssesnv = sir.get_snps_no_annotations(library_ids, name.get_first(), end-2, 
								end+2, min_obs_normal, min_percent, drop_negative_quality);
					}
					if (ssssnv != null && !ssssnv.isEmpty()) {
						compHetTestSS(ssssnv);
						//LB.notice("Splice Site found in gene "  + gene_name);
						process_splice_site_junctions(s1, ssssnv, samples_list, d.get_first(), processingHeight);	
					}
					if (ssesnv != null && !ssesnv.isEmpty()) {
						compHetTestSS(ssesnv);
						//LB.notice("Splice Site found in gene "  + gene_name);
						process_splice_site_junctions(s1, ssesnv, samples_list, (int)(d.get_first() + d.get_second()),
								processingHeight);	
					}
					
				}
				processingHeight += (TRANSCRIPT_HEIGHT * all_length) + SPACING_MODEL_TO_DATA + HORIZ_SPACING;
			}
			
*/			/* Indels */
			processingHeight = (2*HORIZ_SPACING) + SPACING_MODEL_TO_DATA + TRANSCRIPT_HEIGHT;
			/*get all indels */
			String chr_name = split_chr_name(transcr.get(0)).get_first();
			ArrayList<Indel> i = new ArrayList<Indel>();
			
			for (Tuple<Integer, Integer> g : guide) {
				i.addAll(IndelsInRegion.getIndelsLibs(library_ids, chr_name, g.get_first(), g.get_second()));
			}
			if (!i.isEmpty()) {
				//LB.notice(i.size() + " indel found in gene "  + gene_name);
				for (String trans : transcr) {			
					ArrayList<String> exons = transcr_map.get(trans);
					for (String ex : exons) {
						String[] r = ex.split("-");
						int start = Integer.valueOf(r[r.length-2]);
						int end = Integer.valueOf(r[r.length-1]);
						process_indels(s1, i, samples_list, processingHeight,
								start, end, guide, starts);	
					}
					processingHeight += (TRANSCRIPT_HEIGHT * all_length) + SPACING_MODEL_TO_DATA + HORIZ_SPACING;
				}
				compHetTestIndel(i);		//test for compound hets in indels.
			}
			
			
			
			
			/* NEW SNPs */
			for (SNPRecord sr : snps_in_region) {
				boolean dbsnp = false;
				int cancer_count = 0;
				int normal_count = 0;
				
				// ESCA-JAVA0079:
				//process annotations
				ArrayList<String> annotations = sir.get_annotations(sr.get_id());
				for (String a : annotations) {
					if (!dbsnp && a.contains("dbsnp")) {
						dbsnp = true;
					}
				}
				//use summaries: 
				ArrayList<String> ns_tr = new ArrayList<String>();
				ArrayList<String> syn_tr = new ArrayList<String>();
				ArrayList<String> term_tr = new ArrayList<String>();
				ArrayList<String> utr_tr = new ArrayList<String>();
				
				// ESCA-JAVA0076: ignore "magic numbers for fields"
				ArrayList<String> summaries = SNPsInRegion.getSNVsummary(map, sr);
				for (String snp_summary : summaries) {
					String[] parts = snp_summary.split("\t");
					if (parts.length == 1) {
						LB.debug("snp without summary: " + sr.get_id() + "\t" + sr.get_chromosome() + "\t" + sr.get_position());
						/*nothing to do.  these snps dont' have a summary...*/						
					} else if (parts[0].equalsIgnoreCase("syn:"))  {
						syn_tr.add(parts[4]);
					} else if (parts[0].equalsIgnoreCase("3UTR:") || parts[0].equalsIgnoreCase("5UTR:"))  {
						utr_tr.add(parts[4]);
					} else if (parts[0].equalsIgnoreCase("ns:")) {
						String f6 = parts[6];
						if (parts[8].endsWith(">>*")) {
							term_tr.add(f6);
						} else {
							ns_tr.add(f6);
						}
					}
				}

					
				HashMap<Integer, Float> rows = new HashMap<Integer, Float>();
					
				ArrayList<String> libs = SNPsInRegion.getlibraries(sr, min_obs_normal, min_cov, min_percent);			
				for (String l : libs) {
					String[] parts = l.split("\t");
					if (samples_list.containsKey(parts[3])) {
						float het = (float)Integer.valueOf(parts[1])/Integer.valueOf(parts[2]);
						rows.put(samples_list.get(parts[3]), het);
					}
					if (parts[4].equals("cancer")) {
						cancer_count += 1;
					} else if (parts[4].equals("normal")) {
						normal_count += 1;
					}
				}				
				
				/* process what has been collected.*/
				int d = get_indent(sr.get_position(), guide, starts);				 //indent and width
				s1.line(d, MARGIN_TOP-GUIDE_HALF_WIDTH, d, height + TRANSCRIPT_HEIGHT - HORIZ_SPACING,
						COL_SAT,0,0, FLOAT_ONE_HALF, 1);
				double hue = Math.atan((double)cancer_count/normal_count) * COL_SAT /(Math.PI/2);
				double opacity = 1 - ((double) ((cancer_count
						+ normal_count > DB_OPACITY_MAX_LIB) ? DB_OPACITY_MAX_LIB
						: cancer_count + normal_count) / DB_OPACITY_MAX_LIB);
				opacity = ((opacity > 1) ? 1 : opacity); 
				opacity = ((opacity < MIN_OPACITY) ? MIN_OPACITY : opacity);
				s1.line(d, height + TRANSCRIPT_HEIGHT - HORIZ_SPACING + GUIDE_HALF_WIDTH, 
						d, height + TRANSCRIPT_HEIGHT - HORIZ_SPACING + GUIDE_HALF_WIDTH + 5,
						COL_SAT, 				//R
						COL_SAT-(int)(hue),		//G
						0,						//B
						2,						//stroke width
						(float)opacity);		//opacity

				s1.rotateON(SVGWriter.ROTATE_CLOCKWISE, d,
						height + TRANSCRIPT_HEIGHT - HORIZ_SPACING + GUIDE_HALF_WIDTH + MINOR_TEXT_SPACE);
				s1.text(d, height + TRANSCRIPT_HEIGHT - HORIZ_SPACING + GUIDE_HALF_WIDTH + MINOR_TEXT_SPACE,
						POSITION_FONT_SIZE, 0, 0, 0, sr.get_id() + " (" + cancer_count + " - " + normal_count + ")");
				s1.rotateOFF();
				/*process synnonymous variants*/
				process_snp_data(s1, transcr, ns_tr, syn_tr, term_tr, utr_tr, rows, all_length, d);
			}
			
			
//			LB.debug("Gene = " + gene_name + "\tFather = " + compHetFather + "\tMother = " + compHetMother);
/*			compHetTestSnp(snps);
			if (compHet && isCompHet()) {
				assert(cho != null);
				cho.writeln(gene_name);
				LB.notice("Comp Het in : " + gene_name);
				for (String chs : compHetValues) {
					String[] sp = chs.split("\t");					
					
					
					if (!sp[1].equalsIgnoreCase("i") && !sp[1].equalsIgnoreCase("d")) {
						if (SNPMapToSummary.containsKey(Integer.valueOf(sp[1]))) {
							cho.writeln(sp[0] + "\t" + SNPMapToSummary.get(Integer.valueOf(sp[1])));
						} else  {
							cho.writeln(chs);
						}
					} else {
						cho.writeln(chs);	
					}
				}
			}*/
			index(s1, height+INTER_TRANSCRIPT_SPACE);		
			s1.close();
		}		
		
		LB.debug("count + skipped = " + (count + skipped));

		if (compHet) {
			assert(cho != null);
			cho.close();
		}
		
		//multiple sample corrections?
		map.close();
		ens.destroy();
		psqlu.close();
		idbi.close();
		IndelsInRegion.close();
		LB.close();
	}
	
	
	private static void index(SVGWriter s1, int h) {
		
		int top = h;
		
		/* syn snps */
		int i = 50;
		s1.text(i, h, FONT_SIZE_LABEL, 0, 0, 0, "Variations");
		h += INDEX_HEADER_SPACE; 
		s1.rect(i, h, 4, 4, COL_SAT, COL_SAT, 0, 1);
		s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, "Synonymous Snp");
		/* ns snps */
		h += INDEX_LINE_SPACE;
		s1.rect(i, h, 4, 4, 0, COL_SAT, 0, 1);
		s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, "Non Synonymous Snp");
		/* truncating snps */
		h += INDEX_LINE_SPACE;
		s1.rect(i, h, 4, 4, COL_SAT, 0, 0, 1);
		s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, "Truncating variant");
		/* UTR snps */
		h += INDEX_LINE_SPACE;
		s1.rect(i, h, 4, 4, COL_HALF, COL_HALF, COL_HALF, 1);
		s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, "UTR variant");
		/* key to db data */
		
		h += INDEX_HEADER_SPACE;
		s1.text(i, h, FONT_SIZE_LABEL, 0, 0, 0, "Database");
		h += INDEX_LINE_SPACE;
		double hue = Math.atan(1000d) * COL_SAT / (Math.PI/2); //cancer
		s1.line(i, h, i, h + 5,	COL_SAT, COL_SAT-(int)(hue), 0,	2, 1);
		s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, "Cancer - brightness is proportional to number of samples.");
		h += INDEX_LINE_SPACE;
		hue = Math.atan(0d) * COL_SAT / Math.PI; 				//normal
		s1.line(i, h, i, h + 5,	COL_SAT, COL_SAT-(int)(hue), 0,	2, 1);
		s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, "Normal");
		
		//index
		h = top;
		i = 400;
		s1.text(i, h, FONT_SIZE_LABEL, 0, 0, 0, "Expression/Coverage");
		h+= INDEX_HEADER_SPACE;
		s1.rect(i, h, 4, 4, 0, COL_SAT-COL_TRANSC_SHADE, 0, 1);
		s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, "Samples");
		h += INDEX_LINE_SPACE;
		s1.rect(i, h, 4, 4, 0, 0, COL_SAT-COL_TRANSC_SHADE, 1);
		s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, "Normals");
		h += INDEX_LINE_SPACE;
		s1.rect(i, h, 4, 4, COL_SAT-COL_TRANSC_SHADE, COL_SAT-COL_TRANSC_SHADE, 0, 1);
		s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, "Samples - Genomic");
		h += INDEX_LINE_SPACE;
		s1.rect(i, h, 4, 4, 0, COL_SAT-COL_TRANSC_SHADE, COL_SAT-COL_TRANSC_SHADE, 1);
		s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, "Normals - Genomic");
		
		h += INDEX_HEADER_SPACE;
		s1.text(i, h, FONT_SIZE_LABEL, 0, 0, 0, "Indels");
		h += INDEX_LINE_SPACE;
		s1.rect(i, h, 4, 4, COL_SAT, COL_HALF, COL_HALF, 1);
		s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, "Insertions");
		h += INDEX_LINE_SPACE;
		s1.rect(i, h, 4, 4, COL_HALF, COL_HALF, COL_SAT, 1);
		s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, "Deletions");
	
		//order of samples
		h = top;
		i = 800;
		s1.text(i, h, FONT_SIZE_LABEL, 0, 0, 0, "Samples");
		h+= INDEX_HEADER_SPACE;
		for (String s : samples) {
			s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, s);
			h += INDEX_LINE_SPACE;
		}
		
		//order of samples
		if (controls != null && controls.length > 0) {
			h = top;
			i = 875;
			s1.text(i, h, FONT_SIZE_LABEL, 0, 0, 0, "Controls");
			h+= INDEX_HEADER_SPACE;
			for (String s : controls) {
				s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, s);
				h += INDEX_LINE_SPACE;
			}
		}
		
		//order of samples
		if (samples_genome != null && samples_genome.length > 0) {
			h = top;
			i = 950;
			s1.text(i, h, FONT_SIZE_LABEL, 0, 0, 0, "Sample Genomes");
			h+= INDEX_HEADER_SPACE;
			for (String s : samples_genome) {
				s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, s);
				h += INDEX_LINE_SPACE;
			}
		}
		
		//order of samples
		if (controls_genome != null && controls_genome.length > 0) {
			h = top;
			i = 1025;
			s1.text(i, h, FONT_SIZE_LABEL, 0, 0, 0, "Control Genomes");
			h+= INDEX_HEADER_SPACE;
			for (String s : controls_genome) {
				s1.text(i+ INDEX_INDENT_SPACE, h+5, FONT_SIZE_INDEX, 0, 0, 0, s);
				h += INDEX_LINE_SPACE;
			}
		}
		
	}
 

	@SuppressWarnings("unused")
	private static void process_splice_site_junctions(SVGWriter s1, ArrayList<String> snv_data,  
			HashMap<String, Integer> samples_list, int d, int height) {
		for (String s: snv_data) {
			String[] parts = s.split("\t");
			if (samples_list.containsKey(parts[1])) {
				int r = samples_list.get(parts[1]);
				float h = height + (r * TRANSCRIPT_HEIGHT) + ((float)TRANSCRIPT_HEIGHT/2);
				s1.circle(d, h, ((float)TRANSCRIPT_HEIGHT/2), COL_SAT, 0, 0, 1);						
			}
		}
	}

	
	/* *************************** comp het code **************************/
	
	@SuppressWarnings("unused")
	private static void compHetTestSS(ArrayList<String> data) {
		if (compHet) {
			Tuple<Boolean, Boolean> ch = testSpliceSiteForCompHet(data);
			if (ch.get_first()) {
				compHetFather = true;
			}
			if (ch.get_second()){
				compHetMother = true;
			}
		}
	}
/*	
	private static void compHetTestSnp(ArrayList<String> data) {
		if (compHet) {
			Tuple<Boolean, Boolean> ch = testSnpsForCompHet(data);
			if (ch.get_first()) {
				compHetFather = true;
			}
			if (ch.get_second()){
				compHetMother = true;
			}
		}
	}
	*/
	private static void compHetTestIndel(ArrayList<Indel> indels) {
		if (compHet) {
			Tuple<Boolean, Boolean> ch = testIndelForCompHet(indels);
			if (ch.get_first()) {
				compHetFather = true;
			}
			if (ch.get_second()){
				compHetMother = true;
			}
		}	
	}
	
	/*
	private static boolean isCompHet() {
		if (compHetFather && compHetMother) {
			return true;
		} else {
			return false;
		}
	}
	*/
	
	
	
	private static Tuple<Boolean, Boolean> testIndelForCompHet(ArrayList<Indel> indels) {
		
		boolean het_father = false;
		boolean het_mother = false;
		boolean father = false;
		boolean mother = false;
		boolean child = false;
		
		int indelID = indels.get(0).getID();
		
		Collections.sort(indels);		
		for (int i = 0; i < indels.size(); i += 1) {
			Indel rec = indels.get(i);
		//	LB.debug("Indels: " + rec.getManualComment() + "\t" + rec.getID());
			if (rec.getID() == indelID) {
				if (rec.getManualComment().equalsIgnoreCase(samples[0])) {
					father = true;
				} else if (rec.getManualComment().equalsIgnoreCase(samples[1])) {
					mother = true;
				} else if (rec.getManualComment().equalsIgnoreCase(samples[2])) {
					child = true;
				}
			} else {
				if (child && father && !mother) {
					het_father = true;
					compHetValues.add("F\t" + rec.toString());
				}
				if (child && mother && !father) {
					het_mother = true;
					compHetValues.add("M\t" + rec.toString());
				}
				father = false;
				mother = false;
				child = false;
				indelID = rec.getID();
				if (rec.getManualComment().equalsIgnoreCase(samples[0])) {
					father = true;
				} else if (rec.getManualComment().equalsIgnoreCase(samples[1])) {
					mother = true;
				} else if (rec.getManualComment().equalsIgnoreCase(samples[2])) {
					child = true;
				}
			}
		}
		if (child && father && !mother) {
			het_father = true;
			compHetValues.add("F\t" + indels.get(indels.size()-1).toString());
		}
		if (child && mother && !father) {
			het_mother = true;
			compHetValues.add("M\t" + indels.get(indels.size()-1).toString());
		}

		return new Tuple<Boolean,Boolean>(het_father, het_mother);
	}
	
	private static Tuple<Boolean, Boolean> testSpliceSiteForCompHet(ArrayList<String> snv_data) {
		boolean father = false;
		boolean mother = false;
		boolean child = false;
		boolean het_father = false;
		boolean het_mother = false;
		
		//Tested, currently using correct field - parts[1]. LB.debug("testing Splice sites"); 
		for (String s: snv_data) {			
			String[] parts = s.split("\t");
			if (samples[0].equalsIgnoreCase(parts[1])) {
				father = true;
//				LB.debug("Splice Sites in father: " + s);
			}
			if (samples[1].equalsIgnoreCase(parts[1])) {
				mother = true;
//				LB.debug("Splice Sites in mother: " + s);
			}
			if (samples[2].equalsIgnoreCase(parts[1])) {
				child = true;
//				LB.debug("Splice Sites in child: " + s);
			}
		}
		if (child && father && !mother) {
			het_father = true;
			compHetValues.add("F\t" + snv_data.get(0));
		}
		if (child && mother && !father) {
			het_mother = true;
			compHetValues.add("M\t" + snv_data.get(0));
		}
		return new Tuple<Boolean,Boolean>(het_father, het_mother);
	}
	
	
	@SuppressWarnings("unused")
	private static Tuple<Boolean, Boolean> testSnpsForCompHet(ArrayList<String> snps) {
		boolean father = false;
		boolean mother = false;
		boolean child = false;
		boolean het_father = false;
		boolean het_mother = false;
		boolean changes = false;
		int snp_id = -1;
		for (String s: snps) {			
			String[] parts = s.split("\t");
			if (!s.startsWith("\t") ) {
				if (changes && child && father && !mother) {
					het_father = true;
					compHetValues.add("F\t" + snp_id);
				}
				if (changes && child && mother && !father) {
					het_mother = true;
					compHetValues.add("M\t" + snp_id);
				}
				father = false;
				mother = false;
				child = false;		
				changes = false;
				snp_id = Integer.valueOf(parts[0]);
			} else {
				if (parts[1].equalsIgnoreCase("ns:")) { 
					changes = true;
				} else if (changes && !parts[1].equalsIgnoreCase("syn:") && !parts[1].equalsIgnoreCase("3UTR:") 
						&& !parts[1].equalsIgnoreCase("5UTR:") && !parts[1].equalsIgnoreCase("an:")) {
					if (samples[0].equalsIgnoreCase(parts[3])) {
						father = true;
					}
					if (samples[1].equalsIgnoreCase(parts[3])) {
						mother = true;
					}
					if (samples[2].equalsIgnoreCase(parts[3])) {
						child = true;
					}
				}
			}
		}
		if (child && father && !mother) {
			het_father = true;
			compHetValues.add("F\t" + snp_id);
		}
		if (child && mother && !father) {
			het_mother = true;
			compHetValues.add("M\t" + snp_id);
		}
		
		return new Tuple<Boolean,Boolean>(het_father, het_mother);
	}
	
	
	/* ****************************** code for generating image elements *********************************/
	
	
	// ESCA-JAVA0138: ignore too many parameters.
	private static void process_indels(SVGWriter s1, ArrayList<Indel> indels,  
			HashMap<String, Integer> samples_list, int height, int start, int end, 
			ArrayList<Tuple<Integer,Integer>> guide, ArrayList<Tuple<Integer,Float>> starts) {
		for (Indel i: indels) {
			if (i.getRegionEnd() >= start &&  								//check if overlapping
					i.getRegionStart() <= end &&
					samples_list.containsKey(i.getManualComment())) {		//manual comment used to hold library name here.
				int featureStart = (i.getRegionStart() < start) ? start : i.getRegionStart();
				int featureEnd = (i.getRegionEnd() > end) ? end : i.getRegionEnd();
				Tuple<Integer,Float> d = get_indent_length(featureStart, featureEnd, guide, starts);
				int r = samples_list.get(i.getManualComment());
				float h = height + (r * TRANSCRIPT_HEIGHT);
				float w = (d.get_second() < 3 ) ? 3 : d.get_second();
				if (i.getIndelType() == Indel.INSERT) {
					if ((float)i.getIndelCov()/ (i.getRefCov() + i.getIndelCov()) < HET_CUTOFF) {
						s1.triangle(
								d.get_first(), h,		//top left
								d.get_first()+w, h,		//top right
								d.get_first()+w, h+4,				//bottom right 
								COL_SAT, COL_HALF, COL_HALF, 1);
					} else {
						s1.rect((float)d.get_first(), h, w, 5, COL_SAT, COL_HALF, COL_HALF, 1 );
					}
				} else {
					if ((float)i.getIndelCov()/ (i.getRefCov() + i.getIndelCov()) < HET_CUTOFF) {
						s1.triangle(
								d.get_first(), h,		//top left
								d.get_first()+w, h,		//top right
								d.get_first()+w, h+4,				//bottom right 
								COL_HALF, COL_HALF, COL_SAT, 1);
					} else {
						s1.rect((float)d.get_first(), h, w, 5, COL_HALF, COL_HALF, COL_SAT, 1 );
					}
				}
//				LB.debug(i.toString());
//				LB.debug("lib " + i.getManualComment()  + " rect: (" + (float)d.get_first() 
//						+ ", " +  h + ", " + w + ", " + 5 + ", " + COL_SAT 
//						+ ", " + COL_HALF + ", " + COL_HALF + ", " + 1 );
			}
		}
	}
	
	
	
	
	// ESCA-JAVA0138: ignore more than 5 variables in process call.
	private static void process_snp_data(SVGWriter s1, ArrayList<String> transcr, ArrayList<String> ns_tr, 
			ArrayList<String> syn_tr, ArrayList<String> term_tr, ArrayList<String> utr_tr, 
			HashMap<Integer, Float> rows, int sample_size, int d) {
		Set<Integer> row_list = rows.keySet();
		for (int j = 0; j < transcr.size(); j++) {
			Tuple<String, String> cn = split_chr_name(transcr.get(j));
			if (syn_tr.contains(cn.get_second())) {
				for (Integer rw : row_list) {
					float h = ((HORIZ_SPACING) + ((j+1) * (HORIZ_SPACING + SPACING_MODEL_TO_DATA + 5 )) 
							+ (j * TRANSCRIPT_HEIGHT * (sample_size-1)) + (rw * TRANSCRIPT_HEIGHT)) + FLOAT_ONE_HALF ;
					if (rows.get(rw) > HET_CUTOFF) {
						s1.rect(d-2, h, 4, 4, COL_SAT, COL_SAT, 0, 1);
					} else {
						s1.triangle(
								d-2, h,
								d+2, h,
								d-2, h+4, COL_SAT, COL_SAT, 0, 1);
					}
				}
			} 
			if (ns_tr.contains(cn.get_second())) {
				for (Integer rw : row_list) {
					float h = ((HORIZ_SPACING) + ((j+1) * (HORIZ_SPACING + SPACING_MODEL_TO_DATA + 5 )) 
							+ (j * TRANSCRIPT_HEIGHT * (sample_size-1)) + (rw * TRANSCRIPT_HEIGHT)) + FLOAT_ONE_HALF ;
					if (rows.get(rw) > HET_CUTOFF) {
						s1.rect(d-2, h, 4, 4, 0, COL_SAT, 0, 1);
					} else {
						s1.triangle(
								d-2, h,
								d+2, h,
								d-2, h+4, 0, COL_SAT, 0, 1);
					}
				}
			} 
			if (term_tr.contains(cn.get_second())) {
				for (Integer rw : row_list) {
					float h = ((HORIZ_SPACING) + ((j+1) * (HORIZ_SPACING + SPACING_MODEL_TO_DATA + 5 )) 
							+ (j * TRANSCRIPT_HEIGHT * (sample_size-1)) + (rw * TRANSCRIPT_HEIGHT)) + FLOAT_ONE_HALF ;
					if (rows.get(rw) > HET_CUTOFF) {
						s1.rect(d-2, h, 4, 4, COL_SAT, 0, 0, 1);
					} else {
						s1.triangle(
								d-2, h,
								d+2, h,
								d-2, h+4, COL_SAT, 0, 0, 1);
					}
				}
			} 
			if (utr_tr.contains(cn.get_second())) {
				for (Integer rw : row_list) {
					float h = ((HORIZ_SPACING) + ((j+1) * (HORIZ_SPACING + SPACING_MODEL_TO_DATA + 5 )) 
							+ (j * TRANSCRIPT_HEIGHT * (sample_size-1)) + (rw * TRANSCRIPT_HEIGHT)) + FLOAT_ONE_HALF ;
					if (rows.get(rw) > HET_CUTOFF) {
						s1.rect(d-2, h, 4, 4, COL_HALF, COL_HALF, COL_HALF, 1);
					} else {
						s1.triangle(
								d-2, h,
								d+2, h,
								d-2, h+4, COL_HALF, COL_HALF, COL_HALF, 1);
					}
				}
			}
		}
	}
	
	
	
	/**
	 * 
	 * @param start
	 * @param end
	 * @param guide
	 * @param starts
	 * @return A tuple containing the coordinate start of the exon as well as the length of the exon (pixels).
	 */
	private static Tuple<Integer, Float> get_indent_length(int start, int end,
			ArrayList<Tuple<Integer, Integer>> guide, ArrayList<Tuple<Integer,Float>> starts ){
		
		for (int x = 0; x < guide.size(); x++) {
			if (start >= guide.get(x).get_first() &&
					end <= guide.get(x).get_second()) {
				/*LB.debug("Starts at = " + starts.get(x).get_first());
				LB.debug("     width = " + ((start - guide.get(x).get_first())/starts.get(x).get_second())  );*/
				return new Tuple<Integer, Float>(
						(int)(starts.get(x).get_first() + 
								((float)starts.get(x).get_second() * (start - guide.get(x).get_first())
										/(guide.get(x).get_second() - guide.get(x).get_first()))), 
						starts.get(x).get_second() * 
						((end-start)/(float)(guide.get(x).get_second()-guide.get(x).get_first())) ); 
			} 
		}
		LB.error("Could not find Exon of origin in guide.");
		LB.die();
		return null;
	}
	
	private static int get_indent(int position,
			ArrayList<Tuple<Integer, Integer>> guide, ArrayList<Tuple<Integer,Float>> starts ){
		
		for (int x = 0; x < guide.size(); x++) {
			if (position >= guide.get(x).get_first() &&
					position <= guide.get(x).get_second()) {
				return (int)(starts.get(x).get_first() + 
								((float)starts.get(x).get_second() * (position - guide.get(x).get_first())
										/(guide.get(x).get_second() - guide.get(x).get_first()))); 
			} 
		}
		LB.error("Could not find Exon of origin in guide - get_indent only.");
		LB.die();
		return -1;
	}
	
	
	
	private static ArrayList<Tuple<Integer, Integer>> create_guide( 
			ArrayList<String> transcr,
			HashMap<String, ArrayList<String>> transcr_map) {

		
		ArrayList<Tuple<Integer, Integer>> guide = new ArrayList<Tuple<Integer, Integer>>(); 
		for (String trans :transcr) {
			ArrayList<String> exons = transcr_map.get(trans);
			//int num_exons = exons.size();
			for (String ex : exons) {
				String[] d = ex.split("-");
				int start = Integer.valueOf(d[d.length-2]);
				int end = Integer.valueOf(d[d.length-1]);
				//does it overlap with 
				if (guide.isEmpty() || start > guide.get(guide.size()-1).get_second()) {
					guide.add(new Tuple<Integer, Integer>(start, end));					//add to the end
					continue;
				}
				if (end < guide.get(0).get_first()) {
					guide.add(0, new Tuple<Integer, Integer>(start, end));				//add to the start
					continue;
				}
				//else look for overlaps
				
				for (int x = 0; x < guide.size(); x++) {
				//for (Tuple<Integer, Integer> p : guide) {								
					Tuple<Integer, Integer> p = guide.get(x);
					
					if (x+1 < guide.size()) {
						if (start > p.get_second() && end < guide.get(x+1).get_first()) {
							guide.add(x+1, new Tuple<Integer, Integer>(start, end));				//add to the start
							break;
						}
					}
					if (start <= p.get_second() && start >= p.get_first()) {				//but this will work for a first pass.
						//overlap the end of the exon?
						if (end > p.get_second()) {
							p.set_second(end);
							if (x+1 < guide.size() && guide.get(x+1).get_first() <= end) {
								guide.get(x).set_second(Math.max(guide.get(x).get_second(), guide.get(x+1).get_second()));
								guide.remove(x+1);
							}
						}
						break;
					} else if (end >= p.get_first() && end <= p.get_second()) {
						//overlap the start of the exon 
						if (start < p.get_first()) {
							p.set_first(start);
						}
						break;
					} else if (start <= p.get_first() && end >= p.get_second()) {
						//overlap the whole exon.
						if (end > p.get_second()) {
							p.set_second(end);
						}
						if (start < p.get_first()) {
							p.set_first(start);
						}
						break;
					} 
					//LB.warning("got this far, and no conditions satisfied.");	
				}		
			}
		}
		for (int x = 0; x < guide.size() -1; x++) {
			if (guide.get(x).get_second() >= guide.get(x+1).get_first()) {		
				guide.get(x).set_second(Math.max(guide.get(x).get_second(), guide.get(x+1).get_second()));
				guide.remove(x+1);
			}
		}
		return guide;
	}
	
	
	
	
/*	private static float average(float[] a) {
		float  sum = 0; 
		for (float f : a) {
			sum += f;
		}
		return sum/a.length;
	}*/
	
	
	private static String get_transcr_name(String a) {
		String[] all = a.split("-");
		int l = all[all.length-1].length() + all[all.length-2].length() + 2 ;  //the plus 2 is for the two "-" 
		return a.substring(0, a.length()-l);
	}
	
	private static String get_gene_name(String transcr) {
		if (transcr.contains("-")) {
			String[] all = transcr.split("-");
			int l = all[all.length-1].length() + 1 ;  //the plus 2 is for the two "-" 
			return transcr.substring(0, transcr.length()-l);
		} else {
			return transcr;
		}
	}
	
	private static Tuple<String, String> split_chr_name(String name) {
		String[] all = name.split(SEPARATOR); 
		return new Tuple<String, String>(all[0], all[1]); 
	}
	
	
	
}
