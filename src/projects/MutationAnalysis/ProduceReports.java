package src.projects.MutationAnalysis;

import java.io.BufferedReader;
import java.io.IOException;
import java.text.DecimalFormat;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.HTMLOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Triplet;
import src.lib.objects.Tuple;
import src.projects.MutationAnalysis.Utils.AlignmentUtils;
import src.projects.MutationAnalysis.Utils.AnnotationDButils;
import src.projects.MutationAnalysis.Utils.TranscriptomeUtils;
import src.projects.MutationAnalysis.Utils.VariationUtils;
import src.projects.MutationAnalysis.objects.AnnotationSummary;
import src.projects.MutationAnalysis.objects.BioMartAnnotRecord;
import src.projects.MutationAnalysis.objects.Constants;
import src.projects.MutationAnalysis.objects.GenomeCoordinate;
import src.projects.MutationAnalysis.objects.Transcript;
import src.projects.MutationAnalysis.objects.VERIFICATION_TYPE;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.VariationDButils;
import src.projects.VariationDatabase.objects.EnsemblMaps;
import src.projects.VariationDatabase.objects.VariationRecord;

/**
 * 
 * @author alirezak
 * @version 1.0
 * 
 * This annotate gene functions for the genes in a variation cluster report.
 */

//time java_cur -cp .:../lib/mysql-connector-java-5.1.6-bin.jar:../lib/postgresql-9.0-801.jdbc4.jar:../lib/ensj-41.jar:../lib/sam-1.42.jar src/projects/MutationAnalysis/ClusterReports -psql ../lib/PSQL.conf -conf ../lib/constants_hg18.conf -out_path /projects/alirezak_prj/somatic_mutations/compiled.Jan.05.2012/all.variations/snps/predisposed/genomic_samples_excluding_matching_nbls/clustering/lymphoma/alignments_new/htmls/utrs -input_path /projects/alirezak_prj/somatic_mutations/compiled.Jan.05.2012/all.variations/snps/predisposed/genomic_samples_excluding_matching_nbls/clustering/lymphoma/alignments_new/UTR/lymphoma/ -cancer_type neuroblastoma -ucsc_path /projects/remc_bigdata/BLOCS/variation_analysis/Jan.05.2012/lymphoma/ -ucsc_url http://www.bcgsc.ca/downloads/genereg/remcbigdata/BLOCS/variation_analysis/Jan.05.2012/lymphoma/ -biomart_file /projects/alirezak_prj/somatic_mutations/aux_files/mart_export_new.txt -max_pvalue 0.001
public class ProduceReports {

	private static final boolean DEBUG = false;
	private static final boolean getCoverage = true;
	private static boolean lazy = true;
	private ProduceReports(){}
	private static String outPath;
	private static String inputPath;
	private static String psqlFile;
	private static String confFile;
	private static Log_Buffer LB;
	private static PSQLutils psqlu;
	private static PSQLutils psqluAnnDB;
	private static double maxPvalue;
	private static String libraryFile;
	private static String genomePath;
	private static HashMap<String, BioMartAnnotRecord> bioMartAnnotations = null;
	private static String ucscDataPath; ///projects/remc_bigdata/BLOCS/variation_analysis/snps/genome/neuroblastoma/
	private static String biomartFile;
	private static String ucscURL; //= "http://www.bcgsc.ca/downloads/genereg/remcbigdata/BLOCS/variation_analysis/snps/genome/neuroblastoma/";
	private static String targetCancer;	
	private static String variationDatabase;
	private static String annotationDatabase;
	private static HashMap <String, ArrayList <Triplet <Integer, Boolean, String>>> tss; //mapping chromosome to tss.
	private static String genomeVer;
	private static boolean useRelativePath = true;
	private static HashSet<String> libraryNames; //mapping a library name to its matching libraries (i.e. those derived from the same sample).
	private static HashMap<String, String> libraryGenomeBamPath; //mapping a library name to its matching libraries (i.e. those derived from the same sample).
	private static HashMap<String, String> libraryTransBamPath; //mapping a library name to its matching libraries (i.e. those derived from the same sample).
	private static String ucscGeneListFile;
	private static String varPath;
	private static HashMap<String, ArrayList<Transcript>> transcripts; //maps chromosome to list of transcripts in that chromosome.
	private static HashMap<String, ArrayList<Tuple <Integer, String>>> geneStartEnds; //chromosome -> ArrayList <Tuple < gene_start_end, gene_name>>
	private static boolean includeGeneExpr;
	private static String transcriptDataPath;
	private static String regionType;
	private static final int COVERAGE_WINDOW = 1000;
	private static double genomeWiseSomaticMutationRate;

	public static final Comparator< Tuple<Integer, String>> ORDER_GENE_START_END=
		new Comparator<Tuple<Integer, String>>() {
		public int compare(Tuple <Integer, String> e1, 
				Tuple <Integer, String> e2) {
			return e1.get_first() - e2.get_first();
		}
	};
	
	public static final Comparator< Triplet<Integer, Boolean, String>> ORDER_TSS =
		new Comparator<Triplet<Integer, Boolean, String>>() {
		public int compare(Triplet <Integer, Boolean, String> e1, 
				Triplet<Integer, Boolean, String> e2) {
			return e1.get_first() - e2.get_first();
		}
	};

	public static final Comparator< Transcript> ORDER_TRANSCRIPTS =
		new Comparator<Transcript>() {
		public int compare(Transcript e1, 
				Transcript e2) {
			int a = e1.getStart();
			if (!e1.getStrand()){
				a = e1.getEnd();
			}
			int b = e2.getStart();
			if (!e2.getStrand()){
				b = e2.getEnd();
			}
			return a - b;
		}
	};

	static final Comparator< Triplet <Double, ArrayList <String>, ArrayList <String>>> ORDER_ROWS =
		new Comparator<Triplet <Double, ArrayList <String>, ArrayList <String>>>() {
		public int compare(Triplet <Double, ArrayList <String>, ArrayList <String>> e1, 
				Triplet <Double, ArrayList <String>, ArrayList <String>> e2) {
			int r = 0;
			if (e1.get_first() - e2.get_first()<0){
				r = -1;
			} else if (e1.get_first() - e2.get_first()>0){
				r = 1;
			}
			return r; 
		}
	};

	static final Comparator< Tuple <Integer, HashSet <String>>> ORDER_VARIATIONS =
		new Comparator<	Tuple <Integer, HashSet <String>>>() {
		public int compare(	Tuple <Integer, HashSet <String>> e1, 
				Tuple <Integer, HashSet <String>> e2) {
			return e1.get_first() - e2.get_first();
		}
	};



	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_CONF		[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_IN_PATH	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_UCSC_PATH [ParseInput.FIELD_NAME]); //ucsc data path
			add(ParseInput.PARAM_UCSC_URL [ParseInput.FIELD_NAME]); //ucsc url
			add(ParseInput.PARAM_CANCER_TYPE[ParseInput.FIELD_NAME]); //cancer type
			add(ParseInput.PARAM_ANNOT_DB_NAME[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_DB_NAME [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_GENOME_VER	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_LIBRARY_FILE	[ParseInput.FIELD_NAME]); //path to a file with library names and their matching samples (if there are multiple tumor libraries from the same patients they must be treated equally, this file indicate those library ids).
			add(ParseInput.PARAM_UCSC_GENE_FILE [ParseInput.FIELD_NAME]); //path to UCSC gene list.
			add(ParseInput.PARAM_GENOME_PATH[ParseInput.FIELD_NAME]); //path to UCSC gene list.
			add(ParseInput.PARAM_REGION_TYPE[ParseInput.FIELD_NAME]); //annotated region type
			add(ParseInput.PARAM_MIN_VARIATION[ParseInput.FIELD_NAME]); //minimum number of variations in a region
			add(ParseInput.PARAM_VARIATION_PATH	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_SOMATIC_MUTATION_RATE[ParseInput.FIELD_NAME]);
		}
	};

	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{		
			add(ParseInput.PARAM_MAX_PVALUE [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_BIOMART_FILE[ParseInput.FIELD_NAME]); //ucsc url
			add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_INCLUDE_GENE_EXPRESSION[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_RNA_DATA_PATH[ParseInput.FIELD_NAME]); //a path to the file with the RNA_Data_Path informations. Format: genome_lib_name	RNA_lib_name	RNA_Data_path
		}
	};
	private static HashMap<String, String> geneCoordinates;
	private static String allSNVUCSCTrack;
	private static boolean removeRedundantGenes = false;
	private static StringBuffer targetRegionTrackData;
	private static StringBuffer verifiedMutationTrackData;
	private static int minVerfiedVariations;

	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psqlFile 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		confFile =  					pi.get(ParseInput.PARAM_CONF 	[ParseInput.FIELD_NAME]);
		outPath	= 					pi.get(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
		varPath = 					pi.get(ParseInput.PARAM_VARIATION_PATH	[ParseInput.FIELD_NAME]);
		if (outPath == null){
			useRelativePath = true;
		} else {
			useRelativePath = false;
		}
		inputPath = 					pi.get(ParseInput.PARAM_IN_PATH	[ParseInput.FIELD_NAME]);
		ucscDataPath = pi.get(ParseInput.PARAM_UCSC_PATH[ParseInput.FIELD_NAME]);
		ucscURL = pi.get(ParseInput.PARAM_UCSC_URL[ParseInput.FIELD_NAME]);
		biomartFile	= pi.get(ParseInput.PARAM_BIOMART_FILE[ParseInput.FIELD_NAME]);
		maxPvalue = Double.valueOf(pi.get(ParseInput.PARAM_MAX_PVALUE[ParseInput.FIELD_NAME]));
		targetCancer = pi.get(ParseInput.PARAM_CANCER_TYPE[ParseInput.FIELD_NAME]);
		annotationDatabase = pi.get(ParseInput.PARAM_ANNOT_DB_NAME[ParseInput.FIELD_NAME]);
		variationDatabase = pi.get(ParseInput.PARAM_DB_NAME[ParseInput.FIELD_NAME]);
		genomeVer = pi.get(ParseInput.PARAM_GENOME_VER[ParseInput.FIELD_NAME]);
		libraryFile = pi.get(ParseInput.PARAM_LIBRARY_FILE[ParseInput.FIELD_NAME]);
		ucscGeneListFile = pi.get(ParseInput.PARAM_UCSC_GENE_FILE[ParseInput.FIELD_NAME]);
		includeGeneExpr = pi.get_flag(ParseInput.PARAM_INCLUDE_GENE_EXPRESSION[ParseInput.FIELD_NAME]);
		transcriptDataPath = pi.get(ParseInput.PARAM_RNA_DATA_PATH[ParseInput.FIELD_NAME]);
		genomePath = pi.get(ParseInput.PARAM_GENOME_PATH[ParseInput.FIELD_NAME]);
		regionType = pi.get(ParseInput.PARAM_REGION_TYPE[ParseInput.FIELD_NAME]);
		minVerfiedVariations = Integer.valueOf(pi.get(ParseInput.PARAM_MIN_VARIATION [ParseInput.FIELD_NAME]));
		if (includeGeneExpr && transcriptDataPath == null){
			LB.error("need to specify path to the RNA data in order to analyize the gene expression changes.");
			LB.die();
		}
		genomeWiseSomaticMutationRate = Double.valueOf(pi.get(ParseInput.PARAM_SOMATIC_MUTATION_RATE [ParseInput.FIELD_NAME]));
	}

	public static final String htmlHeader(HTMLOut html) {
		String header = "";

		ArrayList<String> rowData = new ArrayList<String>();
		ArrayList<String> rowProp = new ArrayList<String>();

		rowData.add("Rank"); rowProp.add("class=\"header\" width=\"50\""); header += "Rank";
		rowData.add("Region_ID"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Region_ID";
		rowData.add("Closest Gene"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Gene_Name";
		rowData.add("P_Value"); rowProp.add("class=\"header\" width=\"150\""); header += "\t" + "P_Value";
		rowData.add("Coordinate"); rowProp.add("class=\"header\" width=\"180\""); header += "\t" + "Chromosome";
		rowData.add("Length"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Length";
		rowData.add("#Variations"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "# Variations";
		rowData.add("#Verified variations"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "# Verified Variations";
		rowData.add("#Samples with verified variations"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "# Samples with verified mutations";
		rowData.add("#Verified SOMATIC variations"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "# Verified somatic mutations";
		rowData.add("#Samples with SOMATIC variations"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "# Samples with verified somatic mutations";
		rowData.add("Closest TSS"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Colsest gene";
		rowData.add("Distance to closest TSS"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Distance to closest TSS";

		if (includeGeneExpr){
			if (getCoverage){
				rowData.add("Average coverage in mutated samples"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Average coverage in mutated samples";
			}
			rowData.add("RPKM in mutated samples"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "RPKM in mutated samples";
			rowData.add("RPKM in un-mutated samples"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "RPKM in un-mutated samples";
			rowData.add("RPKM fold change"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "RPKM fold change";
		}

		rowData.add("Mutated samples"); rowProp.add("class=\"header\"  width=\"150\""); header += "\t" + "Mutated Samples";
		rowData.add("RefSeq Summary"); rowProp.add("class=\"header\" width=\"500\""); header += "\t" + "RefSeq Summary";
		rowData.add("Aceview Functions"); rowProp.add("class=\"header\"  width=\"500\""); header += "\t" + "Aceview Functions";
		for (String s: BioMartAnnotRecord.header().split("\t")){
			if (s.toLowerCase().contains("description") || s.toLowerCase().contains("definition")){
				rowData.add(s); rowProp.add("class=\"header\"  width=\"300\""); header += "\t" + s;
			} else {
				rowData.add(s); rowProp.add("class=\"header\"  width=\"100\""); header += "\t" + s;
			}
		}


		html.tableRow(rowData, rowProp);
		return header;
	}


	@SuppressWarnings("unused")
	private static void testFiles(String input){

		for (String f:Utils.getFilesInDir(input)) {
			if (!Utils.fileExists(input + "/" + f + "/" + f + ".completed")){
				LB.warning("the completed file does not exists in " + f);
				continue;				
			} 
		}
	}

	private static float getAverageCoverageInRegion(String chromosome, int start, int end, HashSet <String> libs){
		HashMap <String, String> libsBam = new HashMap <String, String> ();
		for (String l:libs){
			if (libraryTransBamPath.get(l) != null){
				libsBam.put(l, libraryTransBamPath.get(l));
			}
		}
		HashMap <String, Float> res = TranscriptomeUtils.getAverageCoverageInRegion(LB, libsBam, new GenomeCoordinate(chromosome, start, end), genomePath, confFile);
		int j=0;
		float sum = 0;
		for (Float f:res.values()){
			if (f != null){
				j++;
				sum += f;
			}
		}

		return sum / j;
	}

	private static void generateHTMLReport(String input, String output){


		FileOut csvFile = new FileOut (LB, output + ".csv", false);
		HTMLOut htmlUnsorted = new HTMLOut(LB, output + ".unsorted.html");
		HTMLOut html = new HTMLOut(LB, output + Constants.HTML_FILE_EXTENTION);
		html.head_fixed_width();
		html.p("<a href=" + allSNVUCSCTrack + "> All SNVs track </a>");
		html.newtable();
		
		htmlUnsorted.p("<a href=" + allSNVUCSCTrack + "> All SNVs track </a>");
		String header = htmlHeader(html);


		csvFile.write(header + "\n");

		htmlUnsorted.head_fixed_width();
		htmlUnsorted.newtable();
		htmlHeader(htmlUnsorted);

		ArrayList <Triplet <Double, ArrayList <String>, ArrayList <String>>> allRows = 
			new ArrayList <Triplet <Double, ArrayList <String>, ArrayList <String>>> ();  

		int c = 0;
		int n = Utils.getFilesInDir(input).length;
		for (String f:Utils.getFilesInDir(input)) {
			if (!Utils.fileExists(input + "/" + f + "/" + f + ".completed")){
				LB.warning("the completed file does not exists in " + f);
				continue;				
			} 
			String [] line;
			FileIn var = new FileIn (LB, input + "/" + f + "/" + f + Constants.VARIATION_FILE_EXTENTION, "\t", false);
			//HashSet <String> mutatedLibs = new HashSet <String> ();
			//HashSet <String> unMutatedLibs = new HashSet <String> (libraryNames.keySet());
			int mutations = 0;
			int unvalidatedMutationRegionEnd= -1;
			int unvalidatedMutationRegionStart = Integer.MAX_VALUE;
			String chromosome = null;
			while( (line = var.get_next()) != null){
				//#type   chr     id      start   end     variation allele        reference       variation_type  number of cancer samples with variation number of normal samples with variation samples with variation  notes
				//I       10      18965520        102437458       102437459                       unknown 3       10      A01429
				if (line[0].startsWith("#")){
					continue;
				}
				mutations ++;
				chromosome = line[1];
				unvalidatedMutationRegionStart = Utils.min2(unvalidatedMutationRegionStart, Integer.valueOf(line[3]));
				unvalidatedMutationRegionEnd = Utils.max2(unvalidatedMutationRegionEnd, Integer.valueOf(line[4]));
			}

			//9_PROMOTER-ZNF717-1645812
			int annotId = -1;
			try{
				annotId = Integer.valueOf(f.split("-")[f.split("-").length-1]);
			} catch (NumberFormatException e){
				
			}
			
			AnnotationSummary annotSummary = null;
			if (annotId != -1){
				annotSummary = AnnotationDButils.getAnnotationSummaryById(annotId);
			}

			if (annotSummary == null){
				//9_unannotated-cluster_97-NA
				//LB.warning("annotation with id " + annotId + " was not found in the database");
				annotSummary = new AnnotationSummary(-1, 
						chromosome, unvalidatedMutationRegionStart, unvalidatedMutationRegionEnd, f.split("-")[1], f.split("-")[1]);
				//continue;
			}

			//reading the summary file
			if (!Utils.fileExists(input + "/" + f + "/" + f + Constants.SUMMARY_FILE_EXTENTION) || 
					!Utils.fileExists(input + "/" + f + "/" + f + Constants.VARIATION_FILE_EXTENTION)){
				//LB.warning("the summary or variation file does not exists in " + f);
				continue;				
			}

			//LB.debug("processing " + input + "/" + f + "/" + f + Constants.SUMMARY_FILE_EXTENTION);

			HashSet <String> libsWithVerifiedMutations = new HashSet <String> ();
			HashMap <String, Integer> libsWithVerifiedMutationsCount = new HashMap <String, Integer> ();
			HashSet <String> libsWithOutVerifiedMutations = new HashSet <String> (libraryNames);
			HashSet <String> libsWithSomaticMutations = new HashSet <String> ();
			
			int totalVariations = 0;
			int somaticMutations = 0;
			int totalVerifiedMutations = 0; 
			int mutationRegionEnd= -1;
			int mutationRegionStart = Integer.MAX_VALUE;
			
			FileIn summary = new FileIn (LB, input + "/" + f + "/" + f + Constants.SUMMARY_FILE_EXTENTION, "", false);
			
			while( (line = summary.get_next()) != null){
				if (line[0].startsWith("#")){
					continue;
				}
				line = line[0].split("\t", -1);
				// ESCA-JAVA0076:
				if (line.length < VariationRecord.getElementsCount()){
					continue;
				}

				// ESCA-JAVA0076:
				//#type   chr     id      start   end     variation allele        reference       variation_type  number of cancer samples with variation number of normal samples with variation samples with variation  notes   validation_results
				//Total variations:15     Verified variations:0   Verified somatic variations:0   Samples with verified variations:0      Samples with verified somatic variations:0
				//I       10      18965520        102437458       102437459                       unknown 3       10      A01429          A01429:NOT_SEEN

				int libIdIndex = VariationRecord.getElementsCount();

				mutationRegionStart = Utils.min2(mutationRegionStart, Integer.valueOf(line[3]));
				mutationRegionEnd = Utils.max2(mutationRegionEnd, Integer.valueOf(line[4]));
				HashSet <String> libsWithVerifiedMutationsForCurrentSnp = new HashSet <String> ();
				boolean isSomatic = false;
				boolean isVerified = false;
				//skipping variations that occur as normal in one sample or more.
				for (String l:line[libIdIndex].split(",")){

					String [] ll = l.split(":");
					if (ll.length < 2){
						LB.error("format error in " + input + "/" + f + "/" + f + Constants.SUMMARY_FILE_EXTENTION);
						LB.error("expects library_id:variation_type seeing " + l);
						LB.die();
					}
					
					if (ll[1].equalsIgnoreCase(VERIFICATION_TYPE.SOMATIC.toString())){
						isSomatic = true;
						isVerified = true;
						libsWithSomaticMutations.add(ll[0]);
						libsWithOutVerifiedMutations.remove(ll[0]);

					}
					if (ll[1].equalsIgnoreCase(VERIFICATION_TYPE.SEEN_STRONG.toString()) ||
						ll[1].equalsIgnoreCase(VERIFICATION_TYPE.SOMATIC.toString())){
						isVerified = true;
						if (libraryNames.contains(ll[0])){
							libsWithVerifiedMutations.add(ll[0]);
							libsWithOutVerifiedMutations.remove(ll[0]);
							if (!libsWithVerifiedMutationsCount.containsKey(ll[0])){
								libsWithVerifiedMutationsCount.put(ll[0], 1);
							} else {
								libsWithVerifiedMutationsCount.put(ll[0], libsWithVerifiedMutationsCount.get(ll[0]) + 1);
							}
							libsWithVerifiedMutationsForCurrentSnp.add(ll[0]);
						}
					}
				}
				totalVariations++;
				if (isSomatic){
					somaticMutations ++;
				}
				if (isVerified) {
					totalVerifiedMutations ++;
				}
			}

			double  p = (annotSummary.getEnd() - annotSummary.getStart() + 1) / (Constants.GENOME_LENGTH);
			double logPv = VariationUtils.logBinomialBasedProb(p, (int) (genomeWiseSomaticMutationRate*Constants.GENOME_LENGTH*libraryNames.size()), totalVerifiedMutations);		
			// ESCA-JAVA0076:
			double pv = Math.pow(10, logPv);
			LB.debug(annotSummary.toString() + "\t" + p + "\t" + logPv + "\t" + pv + "\t" + totalVerifiedMutations + "\t" + (annotSummary.getEnd() - annotSummary.getStart()));

			if (pv > maxPvalue || totalVerifiedMutations < minVerfiedVariations){
				LB.debug("skipping " + annotSummary + " mutations: " + totalVerifiedMutations + " pvalue: " + pv);
				continue;
			}
			Triplet <Double, ArrayList <String>, ArrayList <String>> tableRow = getGeneFunction(annotSummary, f, pv);
			if (tableRow == null){
				// if the p-value is larger than the threshold getGeneFuntion returns null
				LB.debug(pv + " pvalue is high skipping " + annotSummary.toString() );
				continue;
			}
			String dirName = "file://" + input;

			if (useRelativePath){
				if (dirName.endsWith("/")){
					dirName = dirName.substring(0, dirName.length() - 1);
				}
				dirName = "./" + Utils.getFileName(dirName);
			}

			String url =  dirName + "/" + f + "/" + f + Constants.VARIATION_FILE_EXTENTION;

			tableRow.get_second().add(String.valueOf("<a href=" + url + ">" + totalVariations + "</a>")); 			tableRow.get_third().add("");
			url = dirName + "/" + f + "/" + f + Constants.SUMMARY_FILE_EXTENTION;
			tableRow.get_second().add(String.valueOf("<a href=" + url + ">" + totalVerifiedMutations + "</a>")); 			tableRow.get_third().add("");
			tableRow.get_second().add(String.valueOf(libsWithVerifiedMutations.size())); 		tableRow.get_third().add("");
			tableRow.get_second().add(String.valueOf(somaticMutations)); 		tableRow.get_third().add("");
			tableRow.get_second().add(String.valueOf(libsWithSomaticMutations.size())); 		tableRow.get_third().add("");


			Tuple <Integer, String> nearestTSS = findClosestTssDistance(annotSummary.getChr(), (annotSummary.getStart() + annotSummary.getEnd())/2);
			tableRow.get_second().add(nearestTSS.get_second()); 		tableRow.get_third().add("");
			tableRow.get_second().add(String.valueOf(nearestTSS.get_first())); 		tableRow.get_third().add("");

			DecimalFormat formatter = new DecimalFormat("#.#####");

			if (includeGeneExpr){
				Transcript tr = getTranscriptOverlapRegion(annotSummary.getChr(), annotSummary.getStart(), annotSummary.getEnd());
				ArrayList <GenomeCoordinate> gc = new ArrayList <GenomeCoordinate> ();
				gc.add(new GenomeCoordinate(tr.getChromosome(), tr.getStart(), tr.getEnd()));
				HashMap <String, HashMap <String, Float>> mutatedExprData = //maps tr_coordinate to <library_name, RPKM>	
					TranscriptomeUtils.getTranscriptExpressionDataNoDataBaseConnection(LB, libsWithVerifiedMutations, transcriptDataPath, gc, "transcriptome", lazy);
				HashMap <String, HashMap <String, Float>> unMutatedExprData = //maps tr_coordinate to <library_name, RPKM>	
					TranscriptomeUtils.getTranscriptExpressionDataNoDataBaseConnection(LB, libsWithOutVerifiedMutations, transcriptDataPath, gc, "transcriptome", lazy);


				double aveExprMut = 0.0;
				int count = 0;
				for (String k:mutatedExprData.keySet()){
					for (String l:mutatedExprData.get(k).keySet()){
						aveExprMut += mutatedExprData.get(k).get(l);
						count ++;
					}
				}
				if (count == 0){
					aveExprMut = 0;
				} else {
					aveExprMut /= count;
				}
				count = 0;
				double aveExprUnMut = 0.0;
				for (String k:unMutatedExprData.keySet()){
					for (String l:unMutatedExprData.get(k).keySet()){
						aveExprUnMut += unMutatedExprData.get(k).get(l);
						count ++;
					}
				}
				if (count == 0){
					aveExprUnMut = 0;
				} else {
					aveExprUnMut /= count;
				}
				count = 0;

				double change = (aveExprMut - aveExprUnMut);
				if (Math.abs(change) < 0.1){
					change = 0;
				} else {
					change /= (aveExprUnMut + 0.00001);
				}
				if (getCoverage){
					float averageCov = getAverageCoverageInRegion(annotSummary.getChr(), 
							mutationRegionStart - COVERAGE_WINDOW, mutationRegionEnd + COVERAGE_WINDOW, libsWithVerifiedMutations);
					tableRow.get_second().add(formatter.format(averageCov)); 		tableRow.get_third().add("");
				}
				tableRow.get_second().add(formatter.format(aveExprMut)); 		tableRow.get_third().add("");
				tableRow.get_second().add(formatter.format(aveExprUnMut)); 		tableRow.get_third().add("");
				tableRow.get_second().add(formatter.format(change)); 		tableRow.get_third().add("");
			}

			StringBuffer sb = new StringBuffer();
			for (String l:libsWithVerifiedMutationsCount.keySet()){
				if (sb.length() == 0){
					sb.append(l + ":" + libsWithVerifiedMutationsCount.get(l));
				} else {
					sb.append(", " + l + ":" + libsWithVerifiedMutationsCount.get(l));
				}
			}
			tableRow.get_second().add(sb.toString()); 			tableRow.get_third().add("");

			//gene annotation columns
			url = dirName + "/" + f + "/" + f + Constants.HTML_FILE_EXTENTION;
			tableRow.get_second().add(0, "<a href=" + url + ">alignment</a>" ); 			tableRow.get_third().add(0, "");
			getAceViewAnnotations(annotSummary.getDisplayId(),  annotSummary.getChr(), annotSummary.getStart(),  annotSummary.getEnd(), tableRow.get_second(), tableRow.get_third());
			htmlUnsorted.tableRow(tableRow.get_second(), tableRow.get_third());
			htmlUnsorted.flush();
			allRows.add(tableRow);

			LB.debug(" *** processed " + ++c +  "/" + n + " regions");

		}
		
		//creating the target region track data file
		FileOut out = new FileOut (LB, ucscDataPath+"/all_variations_tracks/"+targetCancer+"." + regionType + ".target_regions.track", false);
		out.writeln(targetRegionTrackData.toString());
		out.close();
		html.p("<a href=" + 
				"http://genome.ucsc.edu/cgi-bin/hgTracks?db=" + genomeVer + "&hgt.customText=" + ucscURL + "/" + "/all_variations_tracks/"+targetCancer+"." + regionType + ".target_regions.track" 
				+ ">Target regions track</a>");

		out = new FileOut (LB, ucscDataPath+"/all_variations_tracks/"+targetCancer+"." + regionType + ".verified_variations_in_target_regions.track", false);
		out.writeln(verifiedMutationTrackData.toString());
		out.close();
		html.p("<a href=" + 
				"http://genome.ucsc.edu/cgi-bin/hgTracks?db=" + genomeVer + "&hgt.customText=" + ucscURL + "/" + "/all_variations_tracks/"+targetCancer+ "." + regionType +".verified_variations_in_target_regions.track" 
				+ ">Verfied Variations in target regions</a>");

		htmlUnsorted.endtable();
		htmlUnsorted.close();
		Collections.sort(allRows, ORDER_ROWS);
		
		ArrayList <Double> pvalues = new ArrayList <Double> ();
		for(Triplet <Double, ArrayList <String>, ArrayList <String>> t:allRows){
			pvalues.add(Double.valueOf(t.get_second().get(3)));
		}

		ArrayList <Double> qvalues = VariationUtils.benjaminiCorrection(pvalues);

		int i = 0;
		for(Triplet <Double, ArrayList <String>, ArrayList <String>> t:allRows){
			t.get_second().set(3, qvalues.get(i++)+"");//replacing the pvalues with the adjusted q values
		}
		
		
		i = 0;
		HashSet <String> processed = new HashSet <String> ();
		for(Triplet <Double, ArrayList <String>, ArrayList <String>> t:allRows){
			if (removeRedundantGenes  && !t.get_second().get(1).toLowerCase().equals("na") && 
					processed.contains(t.get_second().get(1))){
				continue;
			}
			String rank = t.get_second().get(0);
			rank = rank.replace(">alignment</a>", ">" + (++i) + "</a>"); //setting the rank
			t.get_second().set(0, rank);

			processed.add(t.get_second().get(1));
			html.tableRow(t.get_second(), t.get_third());
			html.flush();
			String row = "";
			for (String r:t.get_second()){
				if (r == null){
					r = "";
				}
				if (r.contains("<a href")){
					r = r.substring(r.indexOf('>') + 1);
					r = r.substring(0, r.indexOf('<'));
				}
				if (row.length() == 0){
					row = r;
				} else {
					row += "\t" + r;
				}
			}

			csvFile.writeln(row);
		}

		html.endtable();
		html.close();
		csvFile.close();
	}

	/**
	 * Return a transcript that overlaps the given regions
	 * @param chr
	 * @param start
	 * @param end
	 * @return
	 */

	private static Transcript getTranscriptOverlapRegion(String chr, int start,
			int end) {
		Tuple <Integer, Transcript> t1 = findClosestTranscriptStart(chr, start);
		Tuple <Integer, Transcript> t2 = findClosestTranscriptStart(chr, end);

		if (Math.abs(t1.get_first()) < Math.abs(t2.get_first()) ){
			return t1.get_second();
		}
		return t2.get_second();
	}

	/**
	 * Returns a table row containing the function and other annotations of the gene.
	 * If the pvalue of the gene is larger than the threshold it returns null.
	 * @param annotSummary
	 * @param regionPath
	 * @param pvalue
	 * @return
	 */
	private static Triplet <Double, ArrayList <String>, ArrayList <String>> getGeneFunction(AnnotationSummary annotSummary, String regionPath, double pvalue) {
		ArrayList <String> rowData = new ArrayList <String> ();
		ArrayList <String> rowProp = new ArrayList <String> ();

		if (annotSummary == null ){
			return null;
		}

		String chromosome = annotSummary.getChr();
		String regionName = annotSummary.getDisplayId();
		int start = annotSummary.getStart();
		int end = annotSummary.getEnd();
		//returns the number of mutated libraries in each cancer type and the number of mutations in each library
		// ESCA-JAVA0064:
		updateTrackData(annotSummary, inputPath, regionPath, targetCancer, ucscDataPath);
		
		Tuple <Integer, String> g = findClosestGene(chromosome, start, end);

		rowData.add(regionName); rowProp.add("");
		rowData.add(g.get_second()); rowProp.add("");
		rowData.add(String.valueOf(pvalue)); rowProp.add("");

		String url = "http://genome.ucsc.edu/cgi-bin/hgTracks?db=" + genomeVer + "&position=chr" + chromosome + 
		"%3A" + (start - 1000) + "-" + (end + 1000);
		
		rowData.add("<a href=" + url + ">" + chromosome + ":" + start + "-" + end + "</a>"); rowProp.add("");
		rowData.add(String.valueOf(end-start + 1)); rowProp.add("");


		return new Triplet <Double, ArrayList <String>, ArrayList <String>>  (pvalue, rowData, rowProp);

	}

	private static void getAceViewAnnotations(String regionName, String chromosome, int start, int end, ArrayList <String> rowData , ArrayList <String> rowProp){
		Tuple <Integer, String> g = findClosestGene(chromosome, start, end);
		String geneName = g.get_second();
		String geneEnsemblId = "";
		
		if (!DEBUG){
			Tuple <String, String> t = EnsemblMaps.getEnsmeblIDInRegion(geneName, chromosome, start, end);
			if (t != null){
				geneEnsemblId = t.get_second();
			}
		}

		Tuple<ArrayList<String>, ArrayList<String>> aceViewData = null;
		if (!DEBUG){
			aceViewData = getGeneAnnotationFromAceView(geneName);
		}
		if (aceViewData != null){
			rowData.addAll(aceViewData.get_first()); rowProp.addAll(aceViewData.get_second());
		} else {
			for (int i=0; i<Constants.ACEVIEW_COLUMNS; i++){
				rowData.add(""); rowProp.add("");
			}
		}

		Tuple<ArrayList<String>, ArrayList<String>> geneAnnot = null;

		if (!DEBUG){
			geneAnnot = getGeneAnnotationFromBioMart (geneEnsemblId);
		}

		if (geneAnnot != null){
			rowData.addAll(geneAnnot.get_first()); rowProp.addAll(geneAnnot.get_second());
		} else {
			for (int i=0; i<Constants.BIOMART_COLUMNS; i++){
				rowData.add(""); rowProp.add("");
			}
		}

	}
	/**
	 * returns the contents of the AceView page for gene geneId.
	 * @param geneId
	 * @return
	 */
	private static ArrayList <String> getAceViewPageForGene(String geneId){

		String url = "http://www.ncbi.nlm.nih.gov/IEB/Research/Acembly/av.cgi?db=human&c=gene&a=fiche&q="
			+geneId;
		BufferedReader reader = null;
		try {
			LB.debug("retreiveing " + url);
			reader = Utils.readURL(url);
		} catch (Exception e1) {
			return null;
		}

		String line = "";
		ArrayList <String> out = new ArrayList <String> ();
		try {
			while ((line = reader.readLine())!= null) {
				out.add(line);
			}
		} catch (IOException e) {
			return out;
		}
		return out;

	}

	private static Tuple<ArrayList<String>, ArrayList<String>> getGeneAnnotationFromAceView(String geneId) {

		if (geneId == null || geneId.length() == 0){
			return null;
		}
		ArrayList <String> sb = getAceViewPageForGene(geneId);
		if (sb == null || sb.size() == 0){
			return null;
		}
		String refSeqSummary = "";
		String functions = "";

		for (int i=0; i<sb.size();){
			if (sb.get(i).contains("tg_RefSeq_Summary")){
				if (sb.get(i + 1).contains("<br") && sb.get(i + 3).contains("<br") ){
					refSeqSummary = sb.get(i + 2); 
				} else {
					// ESCA-JAVA0119:
					i++;
					continue;
				}
			}

			if (sb.get(i).startsWith("<b>Function:</b>")){
				String url = "http://www.ncbi.nlm.nih.gov/IEB/Research/Acembly/av.cgi?db=human&c=gene&a=fiche&q="
					+geneId;
				functions = sb.get(i).substring(sb.get(i).indexOf("<b>Function:</b>")) + "<a href=" + url + ">:aceview </a>";
			}
			// ESCA-JAVA0119:
			i++;
		}

		ArrayList<String> rowData = new ArrayList <String> ();
		ArrayList<String> propData = new ArrayList <String> ();

		rowData.add(refSeqSummary); propData.add("width=\"200\"");
		rowData.add(functions); propData.add("width=\"200\"");

		return new Tuple<ArrayList<String>, ArrayList<String>> (rowData, propData);
	}

	/**
	 * return HUGO gene name by gene ensemble ID
	 * @param geneId
	 * @return
	 */
	@SuppressWarnings("unused")
	private static String getGeneNameFromBioMart(String geneId) {
		if (bioMartAnnotations == null){
			importBioMartAnnotations(biomartFile);
		}

		if (bioMartAnnotations == null){
			return null;
		}

		if (bioMartAnnotations.containsKey(geneId)){
			//LB.debug(" * IGHE: " + bioMartAnnotations.get(geneId).toString());
			return bioMartAnnotations.get(geneId).getGeneName();
		} else {
			return "";
		}
	}

	private static Tuple<ArrayList<String>, ArrayList<String>> getGeneAnnotationFromBioMart(String geneId) {
		if (bioMartAnnotations == null){
			importBioMartAnnotations(biomartFile);
		}

		if (bioMartAnnotations == null){
			return null;
		}

		ArrayList <String> rowData = new ArrayList <String> ();
		ArrayList <String> propData = new ArrayList <String> ();
		if (bioMartAnnotations.containsKey(geneId)){
			//LB.debug(" * IGHE: " + bioMartAnnotations.get(geneId).toString());
			for(String attr:bioMartAnnotations.get(geneId).getAttrArrayForTable()){
				rowData.add(attr); propData.add("");
			}
		} else {
			for (int i=0; i < BioMartAnnotRecord.NUM_ATTRIBUTES; i++){
				rowData.add(""); propData.add("");
			}				
		}
		return new Tuple<ArrayList<String>, ArrayList<String>> (rowData, propData);
	}

	/*
	 * 0  Ensembl Gene ID	
	 * 1  Ensembl Transcript ID	
	 * 2  Description	
	 * 3  Chromosome Name	 
	 * 4  Gene Start (bp)	
	 * 5  Gene End (bp)	
	 * 6  Associated Gene Name	
	 * 7  Gene Biotype	
	 * 8  Associated Gene DB	
	 * 9  GO Term Accession	
	 * 10 GO Term Name	
	 * 11 GO Term Definition	
	 * 12 GO domain	
	 * 13 GOSlim GOA Description	
	 * 14 GOSlim GOA Accession(s)	
	 * 15 EntrezGene ID	
	 * 16 PUBMED ID	
	 * 17 WikiGene description	
	 * 18 Source
	 * 	
	 * ENSG00000211688 ENST00000390334 TR_J_gene       T cell receptor gamma joining P2 [Source:HGNC Symbol;Acc:12281]                                                         7       38295938        38295997        2951442
	 */ 
	private static void importBioMartAnnotations(String input) {

		if (input == null){
			LB.debug("no biomart file was specified");
			return;
		}

		LB.debug("Loading bioMart annotations from " + input);
		bioMartAnnotations  = new HashMap <String, BioMartAnnotRecord> ();
		FileIn in = new FileIn (LB, input , "", false);
		String [] line = null;
		int lineCount = 0;
		while ((line = in.get_next())!=null){

			String [] ss = line[0].split("\t", -1);
			int start = -1;
			int end = -1;
			if (ss.length < 19){
				continue;
			}
			try{
				start = Integer.parseInt(ss[4]);
				end = Integer.parseInt(ss[5]);
			} catch (Exception e){
				continue;
			}
			// ESCA-JAVA0076:
			String geneName = ss[0];
			lineCount ++;	
			if (lineCount % 100000 == 0){
				LB.debug("processed " + lineCount + " lines"); 
			}
			// ESCA-JAVA0076:
			BioMartAnnotRecord bmr = new BioMartAnnotRecord(ss[0], ss[2], ss[3], start, end, ss[6], ss[7], 
					ss[9], ss[10], ss[11], ss[12], ss[13], ss[14], ss[15], ss[16], ss[17], ss[18] );
			bioMartAnnotations.put(geneName , bmr);
		}

		LB.notice("imported " + bioMartAnnotations.keySet().size() + " annotations from BioMart " + lineCount);

	}

	private static void updateTrackData(AnnotationSummary annotSummary, String input, String regionName, String targetCancer, String ucscDataPath) {

		/**
		#type   chr     id      start   end     variation allele        reference       variation_type  number of cancer samples with variation number of normal samples with variation samples with variation  notes   validation_results

		I       10      18965520        102437458       102437459                       unknown 3       10      A01429          A01429:NOT_SEEN

		 */
		//reading the verified variations


		String [] line = null;

		if (Utils.fileExists(input + "/" + regionName + "/" + regionName + Constants.SUMMARY_FILE_EXTENTION)){
			FileIn in = new FileIn (LB, input + "/" + regionName + "/" + regionName + Constants.SUMMARY_FILE_EXTENTION, "", false);
			LB.debug("reading " + input + "/" + regionName + "/" + regionName + Constants.SUMMARY_FILE_EXTENTION);

			while ((line = in.get_next()) != null){
				//S	3	-1	75916852	75916852	A	G	nc	-1	-1		HS1783:NORMAL
				if (line[0].startsWith("#")){
					continue;
				}
				line = line[0].split("\t", -1);
				if (line.length < VariationRecord.getElementsCount()){
					continue;
				}
				int libIdIndex = VariationRecord.getElementsCount();
				boolean verified = false;
				for (String l:line[libIdIndex].split(",")){
					if (l.split(":")[1].equalsIgnoreCase(VERIFICATION_TYPE.SEEN_STRONG.toString()) ||
						l.split(":")[1].equalsIgnoreCase(VERIFICATION_TYPE.SOMATIC.toString())){
						verified = true;
					}

					if (l.split(":")[1].equalsIgnoreCase(VERIFICATION_TYPE.GERMLINE.toString())){
						verified = false;
						break;
					}

				}
				if (verified){
					int start = Integer.valueOf(line[VariationRecord.getIndexStart()]);
					int end = Integer.valueOf(line[VariationRecord.getIndexEnd()]);
					int cancerCount = line[VariationRecord.getIndexSamples()].split(",").length;
					verifiedMutationTrackData.append("chr"+line[1]+"\t"+start+"\t"+end+"\t"+cancerCount + "\n");
				}
			}
			in.close();
		}
		targetRegionTrackData.append("chr"+annotSummary.getChr()+"\t"+annotSummary.getStart()+"\t"+annotSummary.getEnd()+"\t1\n");
	}

	/**
	 * returns the distance to the closest TSS.
	 * @param string
	 * @param valueOf
	 * @return the distance to the closest TSS. A negative distance indicates the upstream distance from TSS. aSHM occurs 2kb downstream of TSS.
	 */
	private static Tuple <Integer, Transcript> findClosestTranscriptStart(String chromosome, Integer position) {
		if (!transcripts.containsKey(chromosome)){
			LB.error("no tss data available for chromosome " + chromosome);
			LB.die();
		}

		int top = 0;
		int bot = transcripts.get(chromosome).size() - 1;

		while (top <= bot){
			int mid = (top + bot ) / 2;
			int tssMid = transcripts.get(chromosome).get(mid).getStart();
			if (!transcripts.get(chromosome).get(mid).getStrand()){
				tssMid = transcripts.get(chromosome).get(mid).getEnd();
			}
			if (tssMid == position){
				return new Tuple <Integer, Transcript> (0, transcripts.get(chromosome).get(mid));
			}
			if (tss.get(chromosome).get(mid).get_first() > position){
				bot = mid - 1;
			} else {
				top = mid + 1;
			}

		}
		if (top > transcripts.get(chromosome).size() - 1){
			int tssBot = transcripts.get(chromosome).get(bot).getStart();
			if (!transcripts.get(chromosome).get(bot).getStrand()){
				tssBot = transcripts.get(chromosome).get(bot).getEnd();
			}
			if (transcripts.get(chromosome).get(bot).getStrand()){
				return new Tuple <Integer, Transcript> (position - tssBot, transcripts.get(chromosome).get(bot));	
			} else {
				return new Tuple <Integer, Transcript> (tssBot - position, transcripts.get(chromosome).get(bot));
			}
		}
		if (bot < 0){
			int tssTop = transcripts.get(chromosome).get(top).getStart();
			if (!transcripts.get(chromosome).get(top).getStrand()){
				tssTop = transcripts.get(chromosome).get(top).getEnd();
			}

			if (transcripts.get(chromosome).get(top).getStrand()){
				return new Tuple <Integer, Transcript> ( position - tssTop, transcripts.get(chromosome).get(top));	
			} else {
				return new Tuple <Integer, Transcript> (tssTop - position, transcripts.get(chromosome).get(top));
			}
		}

		int distTop;
		if (transcripts.get(chromosome).get(top).getStrand()){
			distTop = position - transcripts.get(chromosome).get(top).getStart();
		} else {
			distTop = transcripts.get(chromosome).get(top).getEnd() - position;
		}

		int distBot;
		if (transcripts.get(chromosome).get(bot).getStrand()){
			distBot= position - transcripts.get(chromosome).get(bot).getStart();	
		} else {
			distBot = transcripts.get(chromosome).get(bot).getEnd() - position;
		}

		if (Math.abs(distBot) < Math.abs(distTop)){
			return new Tuple <Integer, Transcript> (distBot, transcripts.get(chromosome).get(bot));
		}

		return new Tuple <Integer, Transcript> (distTop, transcripts.get(chromosome).get(top));
	}


	/**
	 * returns the distance to the closest TSS.
	 * @param string
	 * @param valueOf
	 * @return the distance to the closest TSS. A negative distance indicates the upstream distance from TSS. aSHM occurs 2kb downstream of TSS.
	 */
	private static Tuple <Integer, String> findClosestTssDistance(String chromosome, Integer position) {
		if (!tss.containsKey(chromosome)){
			LB.error("no tss data available for chromosome " + chromosome);
			LB.die();
		}

		int top = 0;
		int bot = tss.get(chromosome).size() - 1;

		while (top <= bot){
			int mid = (top + bot ) / 2;
			if (tss.get(chromosome).get(mid).get_first() == position){
				return new Tuple <Integer, String> (0, tss.get(chromosome).get(mid).get_third());
			}
			if (tss.get(chromosome).get(mid).get_first() > position){
				bot = mid - 1;
			} else {
				top = mid + 1;
			}

		}
		if (top > tss.get(chromosome).size() - 1){
			if (tss.get(chromosome).get(bot).get_second()){
				return new Tuple <Integer, String> (position - tss.get(chromosome).get(bot).get_first(), tss.get(chromosome).get(bot).get_third());	
			} else {
				return new Tuple <Integer, String> (tss.get(chromosome).get(bot).get_first() - position, tss.get(chromosome).get(bot).get_third());
			}
		}
		if (bot < 0){
			if (tss.get(chromosome).get(top).get_second()){
				return new Tuple <Integer, String> ( position - tss.get(chromosome).get(top).get_first(), tss.get(chromosome).get(top).get_third());	
			} else {
				return new Tuple <Integer, String> (tss.get(chromosome).get(top).get_first() - position, tss.get(chromosome).get(top).get_third() );
			}
		}

		int distTop;
		if (tss.get(chromosome).get(top).get_second()){
			distTop = position - tss.get(chromosome).get(top).get_first();
		} else {
			distTop = tss.get(chromosome).get(top).get_first() - position;
		}

		int distBot;
		if (tss.get(chromosome).get(bot).get_second()){
			distBot= position - tss.get(chromosome).get(bot).get_first();	
		} else {
			distBot = tss.get(chromosome).get(bot).get_first() - position;
		}

		if (Math.abs(distBot) < Math.abs(distTop)){
			return new Tuple <Integer, String> (distBot, tss.get(chromosome).get(bot).get_third());
		}

		return new Tuple <Integer, String> (distTop, tss.get(chromosome).get(top).get_third());
	}

	/**
	 * returns the distance to the closest gene.
	 * @param string
	 * @param position
	 * @return the closest gene and its distance to the position.
	 */
	private static Tuple <Integer, String> findClosestGene(String chromosome, int start, int end) {
		Tuple <Integer, String> s = findClosestGene(chromosome, start);
		Tuple <Integer, String> e = findClosestGene(chromosome, end);
		
		if (s.get_first() < e.get_first()){
			return s;
		}
		return e;
	}
	
	/**
	 * returns the distance to the closest gene.
	 * @param string
	 * @param position
	 * @return the closest gene and its distance to the position.
	 */
	private static Tuple <Integer, String> findClosestGene(String chromosome, int position) {
		if (!geneStartEnds.containsKey(chromosome)){
			LB.error("no tss data available for chromosome " + chromosome);
			LB.die();
		}

		int top = 0;
		int bot = geneStartEnds.get(chromosome).size() - 1;

		while (top <= bot){
			int mid = (top + bot ) / 2;
			if (geneStartEnds.get(chromosome).get(mid).get_first() == position){
				return new Tuple <Integer, String> (0, geneStartEnds.get(chromosome).get(mid).get_second());
			}
			if (geneStartEnds.get(chromosome).get(mid).get_first() > position){
				bot = mid - 1;
			} else {
				top = mid + 1;
			}

		}
		if (top > geneStartEnds.get(chromosome).size() - 1){
			return new Tuple <Integer, String> (Math.abs(position - geneStartEnds.get(chromosome).get(bot).get_first()), geneStartEnds.get(chromosome).get(bot).get_second());	
		}
		if (bot < 0){
			return new Tuple <Integer, String> (Math.abs(position - geneStartEnds.get(chromosome).get(top).get_first()), geneStartEnds.get(chromosome).get(top).get_second());	
		}

		int distTop = Math.abs(position - geneStartEnds.get(chromosome).get(top).get_first());
		int distBot = Math.abs(position - geneStartEnds.get(chromosome).get(bot).get_first());
		if (distBot < distTop){
			return new Tuple <Integer, String> (distBot, geneStartEnds.get(chromosome).get(bot).get_second());
		}
		return new Tuple <Integer, String> (distTop, geneStartEnds.get(chromosome).get(top).get_second());
	}

	private static void loadTss() {
		if (ucscGeneListFile == null){
			tss = null;
			return;
		}
		int FIELD_NUM = 11;
		tss = new HashMap<String, ArrayList <Triplet <Integer, Boolean, String>>> ();
		transcripts = new HashMap<String, ArrayList <Transcript>> ();
		geneCoordinates = new HashMap <String, String> ();
		geneStartEnds = new HashMap <String, ArrayList <Tuple <Integer, String>>> ();
		
		FileIn  in = new FileIn (LB, ucscGeneListFile, "\t", false);
		String [] line = null;
		while( (line = in.get_next()) != null){
			/**
			 * format:
			 * #hg18.knownGene.name    hg18.knownGene.chrom    hg18.knownGene.strand   hg18.knownGene.txStart  hg18.knownGene.txEnd    hg18.knownGene.cdsStart hg18.knownGene.cdsEnd   hg18.knownGene.exonCount        hg18.knownGene.exonStarts       hg18.knownGene.exonEnds hg18.kgXref.geneSymbol
				uc001aaa.2      chr1    +       1115    4121    1115    1115    3       1115,2475,3083, 2090,2584,4121, BC032353
				uc001aaa.3      chr1    +       11873   14409   11873   11873   3       11873,12612,13220,      12227,12721,14409,              uc001aaa.3
			 */

			if (line[0].startsWith("#")){
				continue;
			}

			if (line.length < FIELD_NUM ) {
				LB.error("bad ucsc gene file format");
				LB.debug(""+line.length + "\t" + line[0]);
				LB.die();
			}
			// ESCA-JAVA0076:magic number OK
			String chr = line[1].substring(3);
			int start = Integer.valueOf(line[3]);
			int end = Integer.valueOf(line[4]);
			String geneName = line[10];
			geneCoordinates.put(geneName, chr + ":" + start + "-" + end);
			if (!tss.containsKey(chr)){
				tss.put(chr, new ArrayList <Triplet <Integer, Boolean, String>>());
				transcripts.put(chr, new ArrayList <Transcript> ());
				geneStartEnds.put(chr, new ArrayList <Tuple <Integer, String>> ());
			}
			
			geneStartEnds.get(chr).add(new Tuple <Integer, String> (start, geneName));
			geneStartEnds.get(chr).add(new Tuple <Integer, String> (end, geneName));
			
			if (line[2].equals("+")) {
				tss.get(chr).add(new Triplet <Integer, Boolean, String> (start, true, geneName));
				transcripts.get(chr).add(new Transcript(geneName, chr, start, end, true));
			} else if (line[2].equals("-")) {
				tss.get(chr).add(new Triplet<Integer, Boolean, String> (end, false, geneName));
				transcripts.get(chr).add(new Transcript(geneName, chr, start, end, false));
			}
		}

		for (String k:tss.keySet()){
			Collections.sort(tss.get(k), ORDER_TSS);
			Collections.sort(transcripts.get(k), ORDER_TRANSCRIPTS);
			Collections.sort(geneStartEnds.get(k), ORDER_GENE_START_END);
		}

	}


	private static void init(){
		targetRegionTrackData = new StringBuffer();
		verifiedMutationTrackData = new StringBuffer();
		
		String header = "track type=bedGraph name=\""+ regionType + "\" description=\""+regionType+
		"\" visibility=full color=0,0,0 altColor=0,200,200 priority=20 autoScale=off alwaysZero=on maxHeightPixels=100:100:50 viewLimits=0:10";
		
		//trackData.append(header + "\n");
		//trackData.append("chr"+annotSummary.getChr()+"\t"+annotSummary.getStart()+"\t"+annotSummary.getEnd()+"\t1\n");

		targetRegionTrackData.append(header + "\n");

		verifiedMutationTrackData.append("track type=bedGraph name=\"verified_mutations_"+ regionType + "\" description=\"verified mutations in "+regionType+
		"\" visibility=full color=100,0,0 altColor=0,200,200 priority=20 autoScale=off alwaysZero=on maxHeightPixels=100:100:50 viewLimits=0:10\n");

		String [] line = null;
		libraryNames = new HashSet <String> ();
		libraryGenomeBamPath = new HashMap <String, String> ();
		libraryTransBamPath = new HashMap <String, String> ();

		if (libraryFile != null){
			/*
			 * #Tumour lib	normal libs	Matched transcriptome
				A01413:cancer:SLX-Genome_Shotgun:blood_lymphoma_dlbcl_:/projects/analysis/analysis6/A01413/meta_bwa/A01413_11_lanes.bam	A01437:control:SLX-Genome_Shotgun:blood_lymphoma_dlbcl_:/projects/analysis/analysis6/A01437/meta_bwa/A01437_8_lanes_dupsFlagged.bam	HS0637:cancer:SLX-Transcriptome:blood_lymphoma_dlbcl_:-
			 */
			FileIn in = new FileIn (LB, libraryFile, "\t", true);
			while ((line = in.get_next()) != null){
				if (line[0].contains("#")){
					continue;
				}
				String genomeLib = line[0].split(":")[0];
				libraryNames.add(genomeLib);
				libraryGenomeBamPath.put(genomeLib, line[0].split(":")[4]);
				if (line.length >= 3){
					libraryTransBamPath.put(genomeLib, line[2].split(":")[4]);
				} else {
					libraryTransBamPath.put(genomeLib, null);
				}
			}
			in.close();
		}

		loadTss();

		//creating a track for all the SNVs

		if (!Utils.fileExists(ucscDataPath+"/all_variations_tracks/"+targetCancer+".all_variations.track")){
			Utils.creatDirectory(ucscDataPath+"/all_variations_tracks/");
			/*
			 * #type   chromosome      id      start   end     variation_obs   reference_obs   all_cancer_samples_containg_mutation    all_normal_samples_containg_mutation    target_samples_with_mutation    target_samples_with_mutation_count
			 * 			      variation_type  annotation_records[annotation_id:chromosome|start|end:annotation_type:display_id,...]
				S       10      212034221       51587   51587   C       T       1       0       A01414  1       nc      
				I       10      17952867        57177   57179                   1       0       A01418  1       unknown 
			 */
			VariationUtils.createAllSNPsTrack(
					LB, varPath, ucscDataPath+"/all_variations_tracks/"+targetCancer+".all_variations.track", 
					new HashSet <String> (libraryNames), targetCancer+"_all_SNVs", targetCancer+"_all_SNVs", 9, 1, 3, 4);
		}
		allSNVUCSCTrack = "http://genome.ucsc.edu/cgi-bin/hgTracks?db=" + genomeVer + "&hgt.customText=" + ucscURL + "/" + "/all_variations_tracks/"+targetCancer+".all_variations.track";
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
		LB.debug("here");
		for (String k:Variables.keySet()){
			LB.debug(k + ":" + Variables.get(k));
		}
		parse_input(Variables);		//interprets command line args.
		assert(Variables != null);

		Ensembl.init(LB, "human", confFile, "A");
		Ensembl ens = new Ensembl(LB, "human");
		EnsemblMaps ensMap = new EnsemblMaps(LB, ens); 
		psqlu = new PSQLutils(LB, psqlFile, variationDatabase);
		VariationDButils.init(LB, psqlu);

		psqluAnnDB = new PSQLutils(LB, psqlFile, annotationDatabase);
		AnnotationDButils.init(LB, psqluAnnDB);
		AlignmentUtils.init(LB, psqlu, psqluAnnDB );

		if (useRelativePath ){
			if (inputPath.endsWith("/")){
				outPath = inputPath.substring(0, inputPath.length()-1) + ".report";
			} else {
				outPath = inputPath + ".report";
			}
		}
		LB.debug(outPath);
		init();
		generateHTMLReport(inputPath, outPath);
		psqlu.close();
		psqluAnnDB.close();
		ensMap.close();
		LB.notice("done");
		LB.close();
	}

}

