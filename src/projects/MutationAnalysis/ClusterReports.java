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
import src.lib.objects.SNP;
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
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.VariationDButils;
import src.projects.VariationDatabase.objects.EnsemblMaps;

/**
 * 
 * @author alirezak
 * @version 1.0
 * 
 * This annotate gene functions for the genes in a variation cluster report.
 */

//time java_cur -cp .:../lib/mysql-connector-java-5.1.6-bin.jar:../lib/postgresql-9.0-801.jdbc4.jar:../lib/ensj-41.jar:../lib/sam-1.42.jar src/projects/MutationAnalysis/ClusterReports -psql ../lib/PSQL.conf -conf ../lib/constants_hg18.conf -out_path /projects/alirezak_prj/somatic_mutations/compiled.Jan.05.2012/all.variations/snps/predisposed/genomic_samples_excluding_matching_nbls/clustering/lymphoma/alignments_new/htmls/utrs -input_path /projects/alirezak_prj/somatic_mutations/compiled.Jan.05.2012/all.variations/snps/predisposed/genomic_samples_excluding_matching_nbls/clustering/lymphoma/alignments_new/UTR/lymphoma/ -cancer_type neuroblastoma -ucsc_path /projects/remc_bigdata/BLOCS/variation_analysis/Jan.05.2012/lymphoma/ -ucsc_url http://www.bcgsc.ca/downloads/genereg/remcbigdata/BLOCS/variation_analysis/Jan.05.2012/lymphoma/ -biomart_file /projects/alirezak_prj/somatic_mutations/aux_files/mart_export_new.txt -max_pvalue 0.001
public class ClusterReports {


	private static final boolean DEBUG = true;

	
	private ClusterReports(){}
	private static String outPath;
	private static String inputPath;
	private static String psqlFile;
	private static String confFile;
	private static Log_Buffer LB;
	private static PSQLutils psqlu;
	private static PSQLutils psqluAnnDB;
	private static double maxPvalue;
	private static String libraryFile;
	
	private static HashMap<String, BioMartAnnotRecord> bioMartAnnotations = null;
	private static String ucscDataPath; ///projects/remc_bigdata/BLOCS/variation_analysis/snps/genome/neuroblastoma/
	private static String biomartFile;
	private static String ucscURL; //= "http://www.bcgsc.ca/downloads/genereg/remcbigdata/BLOCS/variation_analysis/snps/genome/neuroblastoma/";
	private static String targetCancer;	
	private static String variationDatabase;
	private static String annotationDatabase;
	private static HashMap <String, ArrayList <Triplet <Integer, Boolean, String>>> tss; //mapping chromosome to tss.
	private static final int TARGET_REGION_NEIGHBOUR_WINDOW = 10000; //the snps in the target region extended by this value at each end will also be created in the UCSC track.
	private static ArrayList <GenomeCoordinate> IGLoci; //the IGHG loci
	
	
	private static String genomeVer;
	private static boolean useRelativePath = true;
	private static HashMap<String, String> libraryNames; //mapping a library name to its matching libraries (i.e. those derived from the same sample). 
	private static String ucscGeneListFile;
	private static String snpPath;
	private static boolean includeSHMAnalysis;
	private static HashMap<String, ArrayList<Transcript>> transcripts;
	private static boolean includeGeneExpr;
	private static String transcriptDataPath;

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
		}
	};

	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{		
			add(ParseInput.PARAM_MAX_PVALUE [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_BIOMART_FILE[ParseInput.FIELD_NAME]); //ucsc url
			add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_SNP_PATH	[ParseInput.FIELD_NAME]); 
			add(ParseInput.PARAM_INCLUDE_SHM[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_INCLUDE_GENE_EXPRESSION[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_RNA_DATA_PATH[ParseInput.FIELD_NAME]); //a path to the file with the RNA_Data_Path informations. Format: genome_lib_name	RNA_lib_name	RNA_Data_path
		}
	};
	
	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psqlFile 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		confFile =  					pi.get(ParseInput.PARAM_CONF 	[ParseInput.FIELD_NAME]);
		outPath	= 					pi.get(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
		snpPath = 					pi.get(ParseInput.PARAM_SNP_PATH	[ParseInput.FIELD_NAME]);
		if (outPath == null){
			useRelativePath = true;
		} else {
			useRelativePath = false;
		}
		inputPath = 					pi.get(ParseInput.PARAM_IN_PATH	[ParseInput.FIELD_NAME]);
		pi.get(ParseInput.PARAM_VARIATION_PATH [ParseInput.FIELD_NAME]);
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
		includeSHMAnalysis = pi.get_flag(ParseInput.PARAM_INCLUDE_SHM[ParseInput.FIELD_NAME]);
		includeGeneExpr = pi.get_flag(ParseInput.PARAM_INCLUDE_GENE_EXPRESSION[ParseInput.FIELD_NAME]);
		transcriptDataPath = pi.get(ParseInput.PARAM_RNA_DATA_PATH[ParseInput.FIELD_NAME]);
		if (includeGeneExpr && transcriptDataPath == null){
			LB.error("need to specify path to the RNA data in order to analyize the gene expression changes.");
			LB.die();
		}
	}

	public static final String htmlHeader(HTMLOut html) {
		String header = "";
		
		ArrayList<String> rowData = new ArrayList<String>();
		ArrayList<String> rowProp = new ArrayList<String>();

		rowData.add("Rank"); rowProp.add("class=\"header\" width=\"50\""); header += "Rank";
		rowData.add("Region_ID"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Region_ID";
		rowData.add("Gene_Name"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Gene_Name";
		rowData.add("P_Value"); rowProp.add("class=\"header\" width=\"150\""); header += "\t" + "P_Value";
		rowData.add("Chromosome"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Chromosome";
		rowData.add("Start"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Start";
		rowData.add("End"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "End";
		rowData.add("Length"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Length";
		rowData.add("#Variations"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "# Variations";
		rowData.add("#Mutated samples"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "# Mutated Samples";
		rowData.add("#Verified variations"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "# Verified Variations";
		rowData.add("#Samples with verified variations"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "# Samples with verified mutations";
		rowData.add("#Verified SOMATIC variations"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "# Verified somatic mutations";
		rowData.add("#Samples with SOMATIC variations"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "# Samples with verified somatic mutations";
		
		rowData.add("Closest Gene"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Colsest gene";
		rowData.add("Distance to closest Gene TSS"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Distance to closest TSS";
		
		if (includeSHMAnalysis){
			rowData.add("SHM indicator"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "SHM indicator";
			rowData.add("Transi/Transv pvalue"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "Transi/Transv pvalue";
			rowData.add("In motif pvalue"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "In motif pvalue";
			rowData.add("G>C to A>T pvalue"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "G>C to A>T pvalue";
		}
		
		if (includeGeneExpr){
			rowData.add("RPKM in mutated samples"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "RPKM in mutated samples";
			rowData.add("RPKM in un-mutated samples"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "RPKM in un-mutated samples";
			rowData.add("RPKM fold change"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "RPKM fold change";
		}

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



	private static void generateHTMLReport(String input, String output){


		FileOut csvFile = new FileOut (LB, output + ".csv", false);
		HTMLOut html = new HTMLOut(LB, output + Constants.HTML_FILE_EXTENTION);
		HTMLOut htmlUnsorted = new HTMLOut(LB, output + ".unsorted.html");
		html.head_fixed_width();
		html.newtable();
		String header = htmlHeader(html);
		
		
		csvFile.write(header);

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

			//9_PROMOTER-ZNF717-1645812
			int annotId = Integer.valueOf(f.split("-")[f.split("-").length-1]);
			AnnotationSummary annotSummary = AnnotationDButils.getAnnotationSummaryById(annotId);

			if (annotSummary == null){
				LB.warning("annotation with id " + annotId + " was not found in the database");
				continue;
			}

			if (includeSHMAnalysis){
				boolean inIG = false;

				for (GenomeCoordinate gc:IGLoci){
					if (gc.getChromosome().equals(annotSummary.getChr())){
						if (VariationUtils.getOverlap(gc.getStart(), gc.getEnd(), annotSummary.getStart(), annotSummary.getEnd()) > 0){
							inIG = true;
							break;
						}
					}
				}


				if (inIG){ //do not include the IgH loci in the results.
					continue;
				}
			}
			//reading the summary file

			if (!Utils.fileExists(input + "/" + f + "/" + f + Constants.SUMMARY_FILE_EXTENTION)){
				LB.warning("the summary file does not exists in " + f);
				continue;				
			}
			
			LB.debug("processing " + input + "/" + f + "/" + f + Constants.SUMMARY_FILE_EXTENTION);
			FileIn summary = new FileIn (LB, input + "/" + f + "/" + f + Constants.SUMMARY_FILE_EXTENTION, "\t", false);

			//number_of_variations_in_VHDB:3	verified_variations:1	samples_with_variations:1

			String [] line = summary.get_next();
			if (line == null){
				LB.warning("the summary file is empty in " + f);
				summary.close();
				continue;				
			}

			int totalVariations = Integer.valueOf(line[0].split(":")[1]);
			int verifiedVariations = Integer.valueOf(line[1].split(":")[1]);
			int samplesWithVariations = Integer.valueOf(line[2].split(":")[1]);
			double TriTrvPvalue = -1;
			double InMotifPvalue = -1;
			double GCtoATPvalue = -1;
			double SHMindicator = -1;

			HashSet <String> libsWithMutations = new HashSet <String> ();
			HashSet <String> libsWithSomaticMutations = new HashSet <String> ();
			int somaticMutations = 0;
			int totalVerifiedMutations = 0; 
			while( (line = summary.get_next()) != null){
				if (includeSHMAnalysis && line[0].startsWith("transition/transvertion pvalue:")){
					//this is the last line
					// eg. :transition/transvertion pvalue:0.6331739717158089       in_motif_pvalue:0.7588345679012346      GCtoAT_pvalue:0.2831802469135802        SHM_indicator:0.5143329789499811
					TriTrvPvalue = Double.valueOf(line[0].split(":")[1]);
					InMotifPvalue= Double.valueOf(line[1].split(":")[1]);
					GCtoATPvalue = Double.valueOf(line[2].split(":")[1]);
					SHMindicator = Double.valueOf(line[3].split(":")[1]);
					break;
					
				}

				// ESCA-JAVA0076:
				if (line.length < 12){
					continue;
				}
				int libIdIndex = line.length - 1;
				boolean isSomatic = false;
				// ESCA-JAVA0076:
				//HS1784:SOMATIC,HS1780:NORMAL

				for (String l:line[libIdIndex].split(",")){
					totalVerifiedMutations ++;
					String [] ll = l.split(":");
					if (ll.length < 2){
						LB.error("format error in " + input + "/" + f + "/" + f + Constants.SUMMARY_FILE_EXTENTION);
						LB.error("expects library_id:variation_type");
						LB.die();
					}
					boolean add = true;
					if (libraryNames.containsKey(ll[0])){
						for (String l3:libraryNames.get(ll[0]).split("\t")){
							if (libsWithMutations.contains(l3)){
								add = false;
								break;
							}
						}
					}
					if (add){
						libsWithMutations.add(ll[0]);
					}
					
					if (ll[1].contentEquals("SOMATIC")){
						isSomatic = true;
						add = true;
						if (libraryNames.containsKey(ll[0])){
							for (String l3:libraryNames.get(ll[0]).split("\t")){
								if (libsWithSomaticMutations.contains(l3)){
									add = false;
									break;
								}
							}
						}
						if (add){
							libsWithSomaticMutations.add(ll[0]);
						}
					}
				}
				
				if (isSomatic){
					somaticMutations ++;
				}
			}
			
			int numUnverifiedMutationsInLibs = 1;
			try{
				numUnverifiedMutationsInLibs = Integer.valueOf(f.split("_")[0]);
			} catch (NumberFormatException e){
				
			}
			double  p = (annotSummary.getEnd() - annotSummary.getStart() + 1) / (Constants.GENOME_LENGTH);
			double pv = VariationUtils.logBinomialBasedProb(p, Constants.NUM_SUMATIC_SNVS * libraryNames.size(), totalVerifiedMutations);		
			//pv = (double) verifiedVariations/(annotSummary.getEnd() - annotSummary.getStart() + 1) + ((double)totalVariations)/100000000.0;
			//pv = 1/(pv + 0.0001);
			// ESCA-JAVA0076:
			pv = Math.pow(10, pv);
			//pv = 1.0/numUnverifiedMutationsInLibs; //just to sort based on the unverified results.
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
			tableRow.get_second().add(String.valueOf(samplesWithVariations)); 		tableRow.get_third().add("");
			url = dirName + "/" + f + "/" + f + Constants.SUMMARY_FILE_EXTENTION;
			tableRow.get_second().add(String.valueOf("<a href=" + url + ">" + verifiedVariations + "</a>")); 			tableRow.get_third().add("");
			tableRow.get_second().add(String.valueOf(libsWithMutations.size())); 		tableRow.get_third().add("");
			tableRow.get_second().add(String.valueOf(somaticMutations)); 		tableRow.get_third().add("");
			tableRow.get_second().add(String.valueOf(libsWithSomaticMutations.size())); 		tableRow.get_third().add("");

			/*
			rowData.add("Closest Gene"); rowProp.add("class=\"header\" width=\"100\"");
			rowData.add("Distance to closest Gene TSS"); rowProp.add("class=\"header\" width=\"100\"");
			 */

			Tuple <Integer, String> nearestTSS = findClosestTssDistance(annotSummary.getChr(), (annotSummary.getStart() + annotSummary.getEnd())/2);
			tableRow.get_second().add(nearestTSS.get_second()); 		tableRow.get_third().add("");
			tableRow.get_second().add(String.valueOf(nearestTSS.get_first())); 		tableRow.get_third().add("");
			
			if (includeSHMAnalysis){
				DecimalFormat formatter = new DecimalFormat("#.#####");
				tableRow.get_second().add(formatter.format(SHMindicator)); 		tableRow.get_third().add("");
				tableRow.get_second().add(formatter.format(TriTrvPvalue)); 		tableRow.get_third().add("");
				tableRow.get_second().add(formatter.format(InMotifPvalue)); 		tableRow.get_third().add("");
				tableRow.get_second().add(formatter.format(GCtoATPvalue)); 		tableRow.get_third().add("");
			}
			if (includeGeneExpr){
				int libIndex = 6;
				//S       4       158116096       G       T       nc      A01418
				FileIn in = new FileIn (LB, input + "/" + f + "/" + f + Constants.VARIATION_FILE_EXTENTION, "\t", true);
				HashSet <String> mutatedLibs = new HashSet <String> ();
				HashSet <String> unMutatedLibs = new HashSet <String> (libraryNames.keySet());
				
				String [] line2;
				DecimalFormat formatter = new DecimalFormat("#0.000");
				while ((line2 = in.get_next()) != null){			
					for (String l:line2[libIndex].split(",")){
						boolean add = true;
						if (libraryNames.get(l) != null){
							for (String l2:libraryNames.get(l).split(",")){
								if (mutatedLibs.contains(l2)){
									add = false;
									break;
								}
							}
						}
						if (add){
							mutatedLibs.add(l);
						}
					}
					for (String l:line2[libIndex].split(",")){
						unMutatedLibs.remove(l);
					}
				}
				in.close();
				Transcript tr = getTranscriptOverlapRegion(annotSummary.getChr(), annotSummary.getStart(), annotSummary.getEnd());
				ArrayList <GenomeCoordinate> gc = new ArrayList <GenomeCoordinate> ();
				gc.add(new GenomeCoordinate(tr.getChromosome(), tr.getStart(), tr.getEnd()));
				HashMap <String, HashMap <String, Float>> mutatedExprData = //maps tr_coordinate to <library_name, RPKM>	
					TranscriptomeUtils.getTranscriptExpressionDataNoDataBaseConnection(LB, mutatedLibs, transcriptDataPath, gc, "transcriptome", true);
				HashMap <String, HashMap <String, Float>> unMutatedExprData = //maps tr_coordinate to <library_name, RPKM>	
					TranscriptomeUtils.getTranscriptExpressionDataNoDataBaseConnection(LB, unMutatedLibs, transcriptDataPath, gc, "transcriptome", true);

				//rowData.add("RPKM in mutated samples"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "RPKM in mutated samples";
				//rowData.add("RPKM in un-mutated samples"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "RPKM in un-mutated samples";
				//rowData.add("RPKM fold change"); rowProp.add("class=\"header\" width=\"100\""); header += "\t" + "RPKM fold change";

				double aveExprMut = 0.0;
				for (String k:mutatedExprData.keySet()){
					for (String l:mutatedExprData.get(k).keySet()){
						aveExprMut += mutatedExprData.get(k).get(l);
					}
				}
				aveExprMut /= mutatedLibs.size();

				double aveExprUnMut = 0.0;
				for (String k:unMutatedExprData.keySet()){
					for (String l:unMutatedExprData.get(k).keySet()){
						aveExprUnMut += unMutatedExprData.get(k).get(l);
					}
				}
				aveExprUnMut /= unMutatedLibs.size();
				
				double change = (aveExprMut - aveExprUnMut);
				if (Math.abs(change) < 0.1){
					change = 0;
				} else {
					change /= (aveExprUnMut + 0.00001);
				}
				tableRow.get_second().add(formatter.format(aveExprMut)); 		tableRow.get_third().add("");
				tableRow.get_second().add(formatter.format(aveExprUnMut)); 		tableRow.get_third().add("");
				tableRow.get_second().add(formatter.format(change)); 		tableRow.get_third().add("");

			}
			
			//gene annotation columns
			url = dirName + "/" + f + "/" + f + Constants.HTML_FILE_EXTENTION;
			tableRow.get_second().add(0, "<a href=" + url + ">alignment</a>" ); 			tableRow.get_third().add(0, "");
			getAceViewAnnotations(annotSummary.getDisplayId(),  annotSummary.getChr(), annotSummary.getStart(),  annotSummary.getEnd(), tableRow.get_second(), tableRow.get_third());
			htmlUnsorted.tableRow(tableRow.get_second(), tableRow.get_third());
			htmlUnsorted.flush();
			allRows.add(tableRow);

			if (c > 5){
				//break;
			}
			if (++c % 100 == 0){
				LB.debug(" *** processed " + c +  "/" + n + " regions");
			}

		}
		htmlUnsorted.endtable();
		htmlUnsorted.close();
		Collections.sort(allRows, ORDER_ROWS);
		ArrayList <Double> pvalues = new ArrayList <Double> ();
		for(Triplet <Double, ArrayList <String>, ArrayList <String>> t:allRows){
			pvalues.add(t.get_first());
		}

		ArrayList <Double> qvalues = VariationUtils.benjaminiCorrection(pvalues);
		int i = 0;

		for(Triplet <Double, ArrayList <String>, ArrayList <String>> t:allRows){
			if (qvalues.get(i) > maxPvalue){
				break;
			}
			t.get_second().set(3, qvalues.get(i)+"");//replacing the pvalues with the adjusted q values
			String rank = t.get_second().get(0);
			rank = rank.replace(">alignment</a>", ">" + (++i) + "</a>"); //setting the rank
			t.get_second().set(0, rank);
			html.tableRow(t.get_second(), t.get_third());
			html.flush();
			String row = "";
			for (String r:t.get_second()){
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
		Tuple <Integer, Transcript> t1 = findClosestTranscript(chr, start);
		Tuple <Integer, Transcript> t2 = findClosestTranscript(chr, end);
		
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

		if (pvalue > maxPvalue){
			return null;
		}

		if (annotSummary == null ){
			return null;
		}

		String chromosome = annotSummary.getChr();
		String regionName = annotSummary.getDisplayId();
		int start = annotSummary.getStart();
		int end = annotSummary.getEnd();
		//returns the number of mutated libraries in each cancer type and the number of mutations in each library
		// ESCA-JAVA0064:
		String trackFileName = createUCSCTracks (annotSummary, inputPath, regionPath, targetCancer, ucscDataPath);

		String geneEnsemblId = "";
		String geneName = "";

		if (!DEBUG){
			Tuple <String, String> t = EnsemblMaps.getEnsmeblIDInRegion(regionName, chromosome, start, end);
			if (t != null){
				geneEnsemblId = t.get_second();
				geneName = getGeneNameFromBioMart(geneEnsemblId);
			}
		}

		//LB.debug("ensemble gene Id " + geneEnsemblId + " for gene " + geneName);
		rowData.add(regionName); rowProp.add("");
		rowData.add(geneName); rowProp.add("");
		rowData.add(String.valueOf(pvalue)); rowProp.add("");
		//http://genome.ucsc.edu/cgi-bin/hgTracks?hgHubConnect.destUrl=..%2Fcgi-bin%2FhgTracks&clade=mammal&org=Human&db=hg18&position=chrX%3A12903146-12905267&hgt.suggest=&hgt.suggestTrack=knownGene&Submit=submit&hgsid=214048747&hgt.newJQuery=1

		String url = "\"http://genome.ucsc.edu/cgi-bin/hgTracks?db=" + genomeVer + "&position=chr" + chromosome + 
		"%3A"+start + "-" + end + "&hgt.customText=" + ucscURL + "/" + trackFileName + "\"";

		String urlText = "http://genome.ucsc.edu/cgi-bin/hgTracks?db=" + genomeVer + "&position=chr" + chromosome + 
		"%3A"+start + "-" + end + "&hgt.customText=" + ucscURL + "/" + trackFileName;

		if (Utils.fileExists(ucscDataPath+"/" + trackFileName)){
			url = "\"http://genome.ucsc.edu/cgi-bin/hgTracks?db=" + genomeVer + "&position=chr" + chromosome + 
			"%3A"+ start + "-" + end + "&hgt.customText=" + ucscURL + "/" + trackFileName + "\"";
			urlText = "http://genome.ucsc.edu/cgi-bin/hgTracks?db=" + genomeVer + "&position=chr" + chromosome + 
			"%3A"+ start + "-" + end + "&hgt.customText=" + ucscURL + "/" + trackFileName;
		}

		rowData.add("<a href=" + url + ">" + chromosome + "</a>"); rowProp.add("");
		//rowData.add(urlText); rowProp.add("");
		rowData.add(String.valueOf(start)); rowProp.add("");
		rowData.add(String.valueOf(end)); rowProp.add("");
		rowData.add(String.valueOf(end-start)); rowProp.add("");
		

		return new Triplet <Double, ArrayList <String>, ArrayList <String>>  (pvalue, rowData, rowProp);

	}

	@SuppressWarnings("unused")
	private static void getAceViewAnnotations(String regionName, String chromosome, int start, int end, ArrayList <String> rowData , ArrayList <String> rowProp){
		String geneEnsemblId = "";
		String geneName = "";

		if (!DEBUG){
			Tuple <String, String> t = EnsemblMaps.getEnsmeblIDInRegion(regionName, chromosome, start, end);
			if (t != null){
				geneEnsemblId = t.get_second();
				geneName = getGeneNameFromBioMart(geneEnsemblId);
			}
		}

		Tuple<ArrayList<String>, ArrayList<String>> aceViewData = null;
		if (!DEBUG){
			aceViewData = getGeneAnnotationFromAceView(geneName);
		}
		if (aceViewData != null){
			rowData.addAll(aceViewData.get_first()); 
			rowProp.addAll(aceViewData.get_second());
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
		//LB.debug(Utils.stringArrayToString(sb,"\n"));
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
				String url = "\"http://www.ncbi.nlm.nih.gov/IEB/Research/Acembly/av.cgi?db=human&c=gene&a=fiche&q="
					+geneId + "\"";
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
			/*
			LB.debug("no information found in biomart for " + geneId + " searching Ensemble for a gene Id");
			String ensGene = EnsemblMaps.getGeneIDInRegion(chromosome, start, end);
			if (ensGene == null || ensGene.length() == 0){
				LB.debug("no gene name found in Enesemble for " + geneId );
				for (int i=0; i < BioMartAnnotRecord.NUM_ATTRIBUTES; i++){
					rowData.add(""); propData.add("");
				}
			} else if (bioMartAnnotations.containsKey(ensGene)){
				//LB.debug(" * IGHE: " + bioMartAnnotations.get(geneId).toString());
				for(String attr:bioMartAnnotations.get(ensGene).getAttrArrayForTable()){
					rowData.add(attr); propData.add("");
				}
			} else {
				LB.debug("no information found in biomart for " + ensGene);
				for (int i=0; i < BioMartAnnotRecord.NUM_ATTRIBUTES; i++){
					rowData.add(""); propData.add("");
				}				
			}	
			 */			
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
				//LB.debug(ss.length + "\t" + Utils.stringArrayToString(line, "\t"));
				continue;
			}
			try{
				start = Integer.parseInt(ss[4]);
				end = Integer.parseInt(ss[5]);
			} catch (Exception e){
				//LB.debug(ss[4] + "\t" + ss[5]);
				continue;
			}
			// ESCA-JAVA0076:
			String geneName = ss[0];
			lineCount ++;	
			if (lineCount % 100000 == 0){
				LB.debug("processed " + lineCount + " lines"); 
			}
			//LB.debug(geneName );
			// ESCA-JAVA0076:
			BioMartAnnotRecord bmr = new BioMartAnnotRecord(ss[0], ss[2], ss[3], start, end, ss[6], ss[7], 
					ss[9], ss[10], ss[11], ss[12], ss[13], ss[14], ss[15], ss[16], ss[17], ss[18] );
			bioMartAnnotations.put(geneName , bmr);
		}

		LB.notice("imported " + bioMartAnnotations.keySet().size() + " annotations from BioMart " + lineCount);

	}

	/**
	 * 
	 * @param annotSummary
	 * @param input
	 * @param regionName
	 * @param targetCancer
	 * @param ucscDataPath
	 * @return
	 */
	private static String createUCSCTracks(AnnotationSummary annotSummary, String input, String regionName, String targetCancer, String ucscDataPath) {

		/**
				#type   chr     id      start   end     obs     ref     synonymous      cancer_count    normal_count    
					libraryIds      id:chr|start|end:name:displayId
					S       1       199675953       108     108     A       C       nc      1       0       HS2660
		 */
		//reading the verified variations




		String [] line = null;
		boolean first = true;

		StringBuffer trackData = new StringBuffer();
		trackData.append("browser position chr"+ annotSummary.getChr() + ":"+ (annotSummary.getStart() - TARGET_REGION_NEIGHBOUR_WINDOW) + "-" 
				+ (annotSummary.getEnd() + TARGET_REGION_NEIGHBOUR_WINDOW) + "\n");

		if (Utils.fileExists(input + "/" + regionName + "/" + regionName + Constants.SUMMARY_FILE_EXTENTION)){
			FileIn in = new FileIn (LB, input + "/" + regionName + "/" + regionName + Constants.SUMMARY_FILE_EXTENTION, "\t", true);
			LB.debug("reading " + input + "/" + regionName + "/" + regionName + Constants.SUMMARY_FILE_EXTENTION);
			
			StringBuffer tmp= new StringBuffer();
			
			String header = "track type=bedGraph name=\""+targetCancer+"_verified\" description=\""+regionName + "_verified_variations" + 
			"\" visibility=full color=250,0,0 altColor=200,0,0 priority=20 autoScale=off alwaysZero=on maxHeightPixels=100:100:50 viewLimits=0:"+libraryNames.size();
			tmp.append(header + "\n");

			boolean found = false;
			while ((line = in.get_next()) != null){
				if(first){
					first = false;
					continue;
				}
				if (line.length == 1){
					//skip empty lines
					continue;
				}
				//S	3	-1	75916852	75916852	A	G	nc	-1	-1		HS1783:NORMAL
				if (line.length < 11){
					//LB.error("error in format " + Utils.stringArrayToString(line, "\t") + "\t" + line.length);
					//LB.die();
					continue;
				}
				int start = Integer.valueOf(line[3]);
				int end = Integer.valueOf(line[4]);
				int cancerCount = line[10].split(",").length;
				tmp.append("chr"+line[1]+"\t"+start+"\t"+end+"\t"+cancerCount + "\n");
				found = true;
			}
			if (found){
				trackData.append(tmp.toString());
			}
			in.close();
		}




		if (Utils.fileExists(input + "/" + regionName + "/" + regionName + Constants.VARIATION_FILE_EXTENTION)){
			StringBuffer tmp= new StringBuffer();
			FileIn in = new FileIn (LB, input + "/" + regionName + "/" + regionName + Constants.VARIATION_FILE_EXTENTION, "\t", false);
			//LB.debug("reading " + input + "/" + regionName + "/" + regionName + Constants.VARIATION_FILE_EXTENTION);
			String header = "track type=bedGraph name=\""+targetCancer+"_all\" description=\""+regionName+ "_all_variations" +
			"\" visibility=full color=0,0,0 altColor=0,0,200 priority=20 autoScale=off alwaysZero=on maxHeightPixels=100:100:50 viewLimits=0:"+libraryNames.size();
			tmp.append(header + "\n");
			boolean found = false;
			while ((line = in.get_next()) != null){
				//S	3	75916725	G	A	nc HS980,HS9370
				if (line.length < 5){
					LB.error("error in format " + Utils.stringArrayToString(line, "\t") + "\t" + line.length);
					LB.die();
				}

				int start = Integer.valueOf(line[2]);
				int end = Integer.valueOf(line[2]);
				int cancerCount = 1; 
				if (line.length == 7){
					cancerCount = line[6].split(",").length;
				}
				tmp.append("chr"+line[1]+"\t"+start+"\t"+end+"\t"+cancerCount + "\n");
				found = true;
			}
			if (found){
				trackData.append(tmp.toString());
			}
			in.close();
		}

		String header = "track type=bedGraph name=\"TARGET_REGION\" description=\""+regionName+
		"\" visibility=full color=0,0,0 altColor=0,200,200 priority=20 autoScale=off alwaysZero=on maxHeightPixels=100:100:50 viewLimits=0:1";
		trackData.append(header + "\n");
		trackData.append("chr"+annotSummary.getChr()+"\t"+annotSummary.getStart()+"\t"+annotSummary.getEnd()+"\t1\n");
		FileOut trackFile = new FileOut(LB, ucscDataPath+"/"+ regionName + ".bed_graph", false);
		trackFile.writeln(trackData.toString());
		trackFile.close();


		return regionName + ".bed_graph";
	}

	/**
	 * returns the distance to the closest TSS.
	 * @param string
	 * @param valueOf
	 * @return the distance to the closest TSS. A negative distance indicates the upstream distance from TSS. aSHM occurs 2kb downstream of TSS.
	 */
	private static Tuple <Integer, Transcript> findClosestTranscript(String chromosome, Integer position) {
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
	
	private static void loadTss() {
		if (ucscGeneListFile == null){
			tss = null;
			return;
		}
		int FIELD_NUM = 11;
		tss = new HashMap<String, ArrayList <Triplet <Integer, Boolean, String>>> ();
		transcripts = new HashMap<String, ArrayList <Transcript>> ();
		
		// ucscGeneListFile: /projects/alirezak_prj/annotation_database/hg18/ucsc-known-genes/hg18-knownGenes.txt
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
			if (!tss.containsKey(chr)){
				tss.put(chr, new ArrayList <Triplet <Integer, Boolean, String>>());
				transcripts.put(chr, new ArrayList <Transcript> ());
			}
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
		}
		
	}

	private static void init(){
		/*
		 * libraries that come from the sample sample (redundant). They need to be treated equally and counted only once.
		 */
		String [] line = null;
		libraryNames = new HashMap <String, String> ();
		if (libraryFile != null){
			/*
			 * lib1	lib2	lib3 ... (all the libraries on one line derived from one sample).
			 */
			FileIn in = new FileIn (LB, libraryFile, "\t", true);
			while ((line = in.get_next()) != null){
				for (int i = 0; i < line.length; i++){
					String mlibs = "";
					for (int j = 0; j < line.length; j++){
						if (i != j){
							if (mlibs.length() != 0){
								mlibs += "\t" + line[j] ;
							} else {
								mlibs += line[j];
							}
						}
					}
					libraryNames.put(line[i], mlibs);
				}
			}
			in.close();
		}

		loadTss();

		if(includeSHMAnalysis){
			/**
			 * From UCSC genome browser
			abParts (uc010gtn.1) at chr22:20715572-21595082 - Parts of antibodies, mostly variable regions.
			abParts (uc010fhl.1) at chr2:89589457-89897555 - Parts of antibodies, mostly variable regions.
			abParts (uc010fhj.1) at chr2:88937989-89411302 - Parts of antibodies, mostly variable regions.
			abParts (uc010axl.1) at chr14:105065301-106352275 - Parts of antibodies, mostly variable regions.
			abParts (uc002stl.2) at chr2:88966183-89377035 - Parts of antibodies, mostly variable regions.
			 **/
			IGLoci = new ArrayList <GenomeCoordinate> ();
			IGLoci.add(new GenomeCoordinate("22", 20715572, 21595082));
			IGLoci.add(new GenomeCoordinate("2", 89589457,89897555));
			IGLoci.add(new GenomeCoordinate("2", 88937989, 89411302));
			IGLoci.add(new GenomeCoordinate("14", 105065301, 106352275));
			IGLoci.add(new GenomeCoordinate("2", 88966183, 89377035));
		}
		loadTss();

		if (!Utils.fileExists(ucscDataPath+"/"+targetCancer+".all_variations.track") && snpPath != null){
			//S       10      -1      60969   60969   A       C       0.1     0.0     0.0     0       GS000001585,GS000001598 2       unknown
			//#id     chr     position        alt     canonical       frequency_in_target_samples     frequency_in_1000genome_samples p_value mutated_1000genome      mutated_libs    mutated_libs_num        snp_type
			//#id     chr     position        alt     canonical       frequency_in_target_samples     frequency_in_1000genome_samples p_value mutated_1000genome      mutated_libs    mutated_libs_num        snp_type
			//-1      19      37838911        C       T       0.45    0.0     0.0     0       GS000001578,GS000001580,GS000001584,GS000001586,GS000001602,HS1794,HS1780,HS1796,HS1802 9       unknown

			VariationUtils.createAllSNPsTrack(LB, snpPath, ucscDataPath+"/"+targetCancer+".all_variations.track", new HashSet <String> (libraryNames.keySet()), targetCancer+"_all_SNVs_not_filtered", targetCancer+"_all_variations", 9, 1, 2, 2);
		}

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

		//Utils.creatDirectory(outPath);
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
		LB.close();
	}

}

