package src.projects.MutationAnalysis.Utils;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;


import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Tuple;
import src.projects.MutationAnalysis.BAMBrowser;
import src.projects.MutationAnalysis.Utils.VariationUtils;
import src.projects.MutationAnalysis.objects.GenomeCoordinate;
import src.projects.MutationAnalysis.objects.Transcript;
import src.projects.VariationDatabase.libs.VariationDButils;
import src.projects.VariationDatabase.objects.LibraryInfo;
import src.projects.Utilities.Utils;

/**
 * Contains utilities for transcriptome data anaylsis 
 * @author alirezak
 * @version 1.0
 */

public class TranscriptomeUtils {

	private static final String GENOME_PATH = "/projects/alirezak_prj/genomes/hg18"; 
	private static final String CONF_FILE = "/home/alirezak/workspaces/workspace/Vancouver_Package/lib/constants_hg18.conf";
	private static final int MAX_REGION_LENGTH = 2000000;
	private static HashMap <String, ArrayList <Tuple <GenomeCoordinate, Float>>> geneExprData = null;
	
	public static final Comparator< Tuple <GenomeCoordinate, Float>> ORDER_BY_COORDINATE =
		new Comparator<Tuple <GenomeCoordinate, Float>>() {
		public int compare(Tuple <GenomeCoordinate, Float>e1, 
				Tuple <GenomeCoordinate, Float>e2) {
			return e1.get_first().compareToStart(e2.get_first());
		}
	};

	private TranscriptomeUtils(){}

	/**
	 * returns the RPKM values for each geneId in the input geneId list. It gets the gene expression data path from the input
	 * @param LB
	 * @param inputFile
	 * @param geneIds
	 * @param expressionType
	 * @return
	 */
	public static HashMap <String, Float> getTranscriptExpressionDataPerLibraryPath 
	(Log_Buffer LB, String inputFile, HashSet <String> geneIds, String expressionType){


		HashMap <String, Float> results = new HashMap <String, Float> ();
		int rpkmIndex = 0;
		int geneIdIndex = 0;

		if (expressionType.toLowerCase().contains("transcript")){
			// ESCA-JAVA0076:
			rpkmIndex = 14;
			geneIdIndex = 15;
		} else if (expressionType.toLowerCase().contains("exon")){
			// ESCA-JAVA0076:
			rpkmIndex = 11;
		} else if (expressionType.toLowerCase().contains("intron")){
			// ESCA-JAVA0076:
			rpkmIndex = 16;
		} else {
			LB.error("1 invalid expression type " + expressionType);
			LB.die();
		}

		/**
		 * the .transcript.normalized file contains:
		 * 
 		-column 1:  gene id
 		-column 2:  transcript id or "merged_<gene_id>" if the analysis was performed in collapse mode
 		-column 3:  chromosome
 		-column 4:  start of the transcript (relative to the positive strand, so start<end)
 		-column 5:  end of the transcript (relative to the positive strand, so start<end)
 		-column 6:  strand of the annotation ("+" or "-")
 		-column 7:  sum of the length of all exons in this transcript or collapsed gene
 		-column 8:  sum of the length of all introns in this transcript or collapsed gene
 		-column 9:  number of fractional reads inside this merged_gene or transcript's exons 
 			(sum of the fraction of each read inside all exons)
 		-column 10: total coverage across all the exons in this merged_gene or transcript 
 			(sum of the coverage depth at each base in all exons)
 		-column 11: number of fractional reads inside this merged_gene or transcript's introns 
 			(sum of the fraction of each read inside all introns)
 		-column 12: total coverage across all the introns in this merged_gene or transcript 
 			(sum of the coverage depth at each base in all introns)
 		-column 13: average coverage over all exons -- 
 			sum of the coverage depth at each base in all exons divided by the sum of the exon lengths)
 		-column 14: average coverage over all introns and exons -- 
 			sum of the coverage depth at each base between the merged_gene or 
 			transcript's start and end divided by the number of bases between the gene's start and end
 		-column 15: normalized coverage (RPKM) -- 
 			(number of fractional reads in all exons in this merged gene or 
 			transcript x 1000000000)/(NORM_TOTAL x sum of the length of all exons in this merged gene or transcript)
 		-column 16: gene symbol (or gene id if symbol is unavailable)
 		-column 17: biotype (or "-" if biotype unavailable)
 		-column 18: gene description (or "-" if description is unavailable)

		The .intron.ratios.normalized file  contains:
 		-column 1: gene id
 		-column 2: transcript id or "merged_<gene_id>" if the analysis was performed in collapse mode
 		-colomn 3: strand of the annotation ("+" or "-")
 		-column 4: intron number (relative to the gene's strand)
 		-column 5: "intron" (annotation type)
 		-column 6: chromosome
 		-column 7: start of the intron (relative to the positive strand, so start<end)
 		-column 8: end of the intron (relative to the positive strand, so start<end)
 		-column 9: number of fractional reads inside this intron's boundaries (sum of the fraction of each read inside this region)
 		-column 10: total coverage across this intron (sum of the coverage depth at each base in this intron)
 		-column 11: collapsed gene or transcript length
 		-column 12: average coverage of the collapsed gene or transcript
 		-column 13: intron length
 		-column 14: average coverage inside this intron-- total coverage across this intron divided by the intron's length
 		-column 15: intron-to-gene coverage ratio: 
 			average intron coverage divided by the average collapsed gene or transcript coverage
 		-column 16: duplicate of column 14
 		-column 17: normalized average coverage inside this intron (RPKM) -- 
 			(number of this intron's fractional reads x 1000000000) / (NORM_TOTAL x intron length)


		The .exon.normalized file  contains:
 		-column 1: gene id
 		-column 2: transcript id or "merged_<gene_id>" if the analysis was performed in collapse mode
 		-colomn 3: strand of the annotation ("+" or "-")
 		-column 4: exon number (relative to the gene's strand)
 		-column 5: "exon" (annotation type)
 		-column 6: chromosome
 		-column 7: start of the exon (relative to the positive strand, so start<end)
 		-column 8: end of the exon (relative to the positive strand, so start<end)
 		-column 9: number of fractional reads inside this exon's boundaries (sum of the fraction of each read inside this region)
 		-column 10: total coverage across this exon (sum of the coverage depth at each base in this exon)
 		-column 11: average coverage inside this exon-- total coverage across this exon divided by the exon's length
 		-column 12: normalized average coverage inside this exon (RPKM) -- 
 			(number of this exon's fractional reads x 1000000000) / (NORM_TOTAL x exon length)

		 */

		FileIn in = new FileIn (LB, inputFile, "\t", true);		
		String [] line = null;

		while ((line = in.get_next()) != null){

			if (geneIds.contains(line[geneIdIndex])){
				//LB.debug("found gene " + line[geneIdIndex] + "\tRPKM:" + Float.valueOf(line[rpkmIndex]));
				results.put(line[geneIdIndex], Float.valueOf(line[rpkmIndex]));
			}
			if (results.keySet().size() == geneIds.size()){
				//found the expression for all the genes in the input list.
				break;
			}
		}
		in.close();
		return results;
	}

	/**
	 * returns the RPKM values for each gene coordinate in the input geneCoordinates list. It gets the gene expression data path from the inputFile
	 * @param LB
	 * @param inputFile
	 * @param geneCoordinates
	 * @param expressionType
	 * @return
	 */
	public static HashMap <String, Float> getTranscriptExpressionDataPerLibraryPathLazy 
	(Log_Buffer LB, String inputFile, ArrayList <GenomeCoordinate> geneCoordinates, String expressionType){

		HashMap <String, Float> results = new HashMap <String, Float> ();


		if (geneExprData == null || !geneExprData.containsKey(inputFile)){
			if (!readExprData(LB, inputFile, expressionType)){
				LB.debug("cannot read the expr data from "  + inputFile);
				return results;
			}
		}
		ArrayList <Tuple <GenomeCoordinate, Float>> exprData = geneExprData.get(inputFile);
		
		for (GenomeCoordinate g:geneCoordinates){
			for (int i = getLastIndex(exprData, g); i >= 0; i--){
				if (!exprData.get(i).get_first().getChromosome().equals(g.getChromosome()) || 
					exprData.get(i).get_first().getStart() + MAX_REGION_LENGTH < g.getStart()	){
					break;
				}
				int start = exprData.get(i).get_first().getStart();
				int end = exprData.get(i).get_first().getEnd();
				float rpkm = exprData.get(i).get_second();
				int overlap = VariationUtils.getOverlap(start, end, g.getStart(), g.getEnd());
				float ratio = overlap/(float) (end - start + 1);

				if (ratio > 0){
					//ratio will be negative if regions dont overlap
					String key = g.toString();
					if (!results.containsKey(key)){
						results.put(key, (float) 0.0);
					}
					results.put(key, results.get(key) + ratio*rpkm);
				}

			}
		}
		
		return results;
	}

	
	/**
	 * assuming that the regions are sorted in decreasing order based on the start of the region, 
	 * this function returns the index of the element whose start is maximum that is less than g.end
	 * @param exprData
	 * @param g
	 * @return
	 */
	private static int getLastIndex(ArrayList<Tuple<GenomeCoordinate, Float>> exprData,		GenomeCoordinate g) {

		int top = 0;
		int bot = exprData.size() - 1;
		int mid = 0;
		while (top <=bot){
			mid = (top + bot)/2;
			if (exprData.get(mid).get_first().getChromosome().compareTo(g.getChromosome()) < 0){
				top = mid + 1;
				continue;
			}
			if (exprData.get(mid).get_first().getChromosome().compareTo(g.getChromosome()) > 0){
				bot = mid - 1;
				continue;
			}
			if (exprData.get(mid).get_first().getStart() < g.getEnd()){
				top = mid + 1;
				continue;
			}
			if (exprData.get(mid).get_first().getStart() > g.getEnd()){
				bot = mid - 1;
				continue;
			}
			break;
		}
		if (exprData.get(mid).get_first().getStart() > g.getEnd()){
			while (exprData.get(mid).get_first().getStart() > g.getEnd()
					&& exprData.get(mid).get_first().getChromosome().equals(g.getChromosome())){
				mid --;
			}
			mid ++;
		}
		
		if (exprData.get(mid).get_first().getStart() < g.getEnd()){
			while (exprData.get(mid).get_first().getStart() < g.getEnd() 
					&& exprData.get(mid).get_first().getChromosome().equals(g.getChromosome()) ){
				mid ++;
			}
			mid --;
		}

		return mid;
	}

	private static boolean readExprData(Log_Buffer LB, String inputFile, String expressionType) {
		if (geneExprData == null){
			geneExprData = new HashMap <String, ArrayList <Tuple <GenomeCoordinate, Float>>> ();
		}
		
		if (!geneExprData.containsKey(inputFile)){
			geneExprData.put(inputFile, new ArrayList <Tuple <GenomeCoordinate, Float>>());
		} else {
			geneExprData.put(inputFile, new ArrayList <Tuple <GenomeCoordinate, Float>>());
			LB.warning("gene expression data for " + inputFile + " has already been computed");
		}
		
		int rpkmIndex = 0;
		int chrIndex = 0;
		int startIndex = 0;
		int endIndex = 0;
		int oldrpkmIndex = 0;
		int oldchrIndex = 0;
		int oldstartIndex = 0;
		int oldendIndex = 0;


		if (expressionType.toLowerCase().contains("transcript")){
			// ESCA-JAVA0076:
			rpkmIndex = 14;
			chrIndex = 2;
			startIndex = 3;
			endIndex = 4;

			oldrpkmIndex = 15;
			oldchrIndex = 3;
			oldstartIndex = 4;
			oldendIndex = 5;

			/** old format
			 * The .transcript.normalized file contains:
					-column 1: gene id from the database.
					-column 2: transcript id from the database.
					-colomn 3: strand of the annotation.
					-column 4: chromosome of the annotation.
					-column 5: start of the transcript (on positive strand: start<end).
					-column 6: end of the transcript (on positive strand: start<end).
					-column 7: sum of the length of all exons.
					-column 8: sum of the length of all introns.
					-column 9: number of full read found on the exonic part of the transcript (only complete read are counted).
					-column 10: number of fractional read found on the exonic part of the transcript (all pieces of reads are added).
					-column 11: number of bases of reads found on the exonic part of the transcript (all the bases of all reads are added).
					-column 12: number of full read found on the intronic part of the transcript (only complete read are counted).
					-column 13: number of fractional read found on the intronic part of the transcript (all pieces of reads are added).
					-column 14: number of bases of reads found on the intronic part of the transcript (all the bases of all reads are added).
					-column 15: coverage -- number of bases of reads found in this all the exons from this transcript divided by the sum of this transcript's exon lengths
					-column 16: normalized coverage (RPKM) -- (number of fractional reads*1000000000)/(total number of fractional_reads * region length) where the total is only including exon-mapped non-mitochondrial reads

			 */

		} else if (expressionType.toLowerCase().contains("exon")){
			// ESCA-JAVA0076:
			rpkmIndex = 11;
			chrIndex = 5;
			// ESCA-JAVA0076:
			startIndex = 6;
			// ESCA-JAVA0076:
			endIndex = 7;

		} else if (expressionType.toLowerCase().contains("intron")){
			// ESCA-JAVA0076:
			rpkmIndex = 16;
			chrIndex = 5;
			// ESCA-JAVA0076:
			startIndex = 6;
			// ESCA-JAVA0076:
			endIndex = 7;
		} else {
			LB.error("2 invalid expression type " + expressionType);
			LB.die();
		}

		/**
		 * the .transcript.normalized file contains:
		 * 
		 * ENSG00000000457	merged_ENSG00000000457	1	168088839	168129670	-	3036	37796	2842.8	213210	328.36	24627	70.2273	5.8248	11.0926	SCYL3	protein_coding	Protein-associating_with_the_carboxyl-terminal_domain_of_ezrin_(Ezrin-binding_protein_PACE-1)(SCY1-like_protein_3)_[Source:UniProtKB/Swiss-Prot;Acc:Q8IZE3]
		-column 1:  gene id
		-column 2:  transcript id or "merged_<gene_id>" if the analysis was performed in collapse mode
		-column 3:  chromosome
		-column 4:  start of the transcript (relative to the positive strand, so start<end)
		-column 5:  end of the transcript (relative to the positive strand, so start<end)
		-column 6:  strand of the annotation ("+" or "-")
		-column 7:  sum of the length of all exons in this transcript or collapsed gene
		-column 8:  sum of the length of all introns in this transcript or collapsed gene
		-column 9:  number of fractional reads inside this merged_gene or transcript's exons 
			(sum of the fraction of each read inside all exons)
		-column 10: total coverage across all the exons in this merged_gene or transcript 
			(sum of the coverage depth at each base in all exons)
		-column 11: number of fractional reads inside this merged_gene or transcript's introns 
			(sum of the fraction of each read inside all introns)
		-column 12: total coverage across all the introns in this merged_gene or transcript 
			(sum of the coverage depth at each base in all introns)
		-column 13: average coverage over all exons -- 
			sum of the coverage depth at each base in all exons divided by the sum of the exon lengths)
		-column 14: average coverage over all introns and exons -- 
			sum of the coverage depth at each base between the merged_gene or 
			transcript's start and end divided by the number of bases between the gene's start and end
		-column 15: normalized coverage (RPKM) -- 
			(number of fractional reads in all exons in this merged gene or 
			transcript x 1000000000)/(NORM_TOTAL x sum of the length of all exons in this merged gene or transcript)
		-column 16: gene symbol (or gene id if symbol is unavailable)
		-column 17: biotype (or "-" if biotype unavailable)
		-column 18: gene description (or "-" if description is unavailable)

	The .intron.ratios.normalized file  contains:
		-column 1: gene id
		-column 2: transcript id or "merged_<gene_id>" if the analysis was performed in collapse mode
		-colomn 3: strand of the annotation ("+" or "-")
		-column 4: intron number (relative to the gene's strand)
		-column 5: "intron" (annotation type)
		-column 6: chromosome
		-column 7: start of the intron (relative to the positive strand, so start<end)
		-column 8: end of the intron (relative to the positive strand, so start<end)
		-column 9: number of fractional reads inside this intron's boundaries (sum of the fraction of each read inside this region)
		-column 10: total coverage across this intron (sum of the coverage depth at each base in this intron)
		-column 11: collapsed gene or transcript length
		-column 12: average coverage of the collapsed gene or transcript
		-column 13: intron length
		-column 14: average coverage inside this intron-- total coverage across this intron divided by the intron's length
		-column 15: intron-to-gene coverage ratio: 
			average intron coverage divided by the average collapsed gene or transcript coverage
		-column 16: duplicate of column 14
		-column 17: normalized average coverage inside this intron (RPKM) -- 
			(number of this intron's fractional reads x 1000000000) / (NORM_TOTAL x intron length)


	The .exon.normalized file  contains:
		-column 1: gene id
		-column 2: transcript id or "merged_<gene_id>" if the analysis was performed in collapse mode
		-colomn 3: strand of the annotation ("+" or "-")
		-column 4: exon number (relative to the gene's strand)
		-column 5: "exon" (annotation type)
		-column 6: chromosome
		-column 7: start of the exon (relative to the positive strand, so start<end)
		-column 8: end of the exon (relative to the positive strand, so start<end)
		-column 9: number of fractional reads inside this exon's boundaries (sum of the fraction of each read inside this region)
		-column 10: total coverage across this exon (sum of the coverage depth at each base in this exon)
		-column 11: average coverage inside this exon-- total coverage across this exon divided by the exon's length
		-column 12: normalized average coverage inside this exon (RPKM) -- 
			(number of this exon's fractional reads x 1000000000) / (NORM_TOTAL x exon length)

		 */

		FileIn in = new FileIn (LB, inputFile, "\t", true);		
		String [] line = null;

		LB.debug(inputFile);
		while ((line = in.get_next()) != null){
			String chr = line[chrIndex];
			int start = 0, end = 0;
			float rpkm = (float) 0.0;
			if (chr.equals("-") || chr.equals("+") ){
				//using oldformat
				chr = line[oldchrIndex];
				start = Integer.valueOf(line[oldstartIndex]);
				end = Integer.valueOf(line[oldendIndex]);
				rpkm = Float.valueOf(line[oldrpkmIndex]);
			} else {
				start = Integer.valueOf(line[startIndex]);
				end = Integer.valueOf(line[endIndex]);
				rpkm = Float.valueOf(line[rpkmIndex]);
			}
			geneExprData.get(inputFile).add(new Tuple <GenomeCoordinate, Float> (new GenomeCoordinate(chr, start, end), rpkm));
		}
		in.close();
		Collections.sort(geneExprData.get(inputFile), ORDER_BY_COORDINATE);
		return true;
	}

	/**
	 * returns the RPKM values for each gene coordinate in the input geneCoordinates list. It gets the gene expression data path from the inputFile
	 * @param LB
	 * @param inputFile
	 * @param geneCoordinates
	 * @param expressionType
	 * @return
	 */
	public static HashMap <String, Float> getTranscriptExpressionDataPerLibraryPath 
	(Log_Buffer LB, String inputFile, ArrayList <GenomeCoordinate> geneCoordinates, String expressionType){

		HashMap <String, Float> results = new HashMap <String, Float> ();

		int rpkmIndex = 0;
		int chrIndex = 0;
		int startIndex = 0;
		int endIndex = 0;
		int oldrpkmIndex = 0;
		int oldchrIndex = 0;
		int oldstartIndex = 0;
		int oldendIndex = 0;


		if (expressionType.toLowerCase().contains("transcript")){
			// ESCA-JAVA0076:
			rpkmIndex = 14;
			chrIndex = 2;
			startIndex = 3;
			endIndex = 4;

			oldrpkmIndex = 15;
			oldchrIndex = 3;
			oldstartIndex = 4;
			oldendIndex = 5;

			/** old format
			 * The .transcript.normalized file contains:
					-column 1: gene id from the database.
					-column 2: transcript id from the database.
					-colomn 3: strand of the annotation.
					-column 4: chromosome of the annotation.
					-column 5: start of the transcript (on positive strand: start<end).
					-column 6: end of the transcript (on positive strand: start<end).
					-column 7: sum of the length of all exons.
					-column 8: sum of the length of all introns.
					-column 9: number of full read found on the exonic part of the transcript (only complete read are counted).
					-column 10: number of fractional read found on the exonic part of the transcript (all pieces of reads are added).
					-column 11: number of bases of reads found on the exonic part of the transcript (all the bases of all reads are added).
					-column 12: number of full read found on the intronic part of the transcript (only complete read are counted).
					-column 13: number of fractional read found on the intronic part of the transcript (all pieces of reads are added).
					-column 14: number of bases of reads found on the intronic part of the transcript (all the bases of all reads are added).
					-column 15: coverage -- number of bases of reads found in this all the exons from this transcript divided by the sum of this transcript's exon lengths
					-column 16: normalized coverage (RPKM) -- (number of fractional reads*1000000000)/(total number of fractional_reads * region length) where the total is only including exon-mapped non-mitochondrial reads

			 */

		} else if (expressionType.toLowerCase().contains("exon")){
			// ESCA-JAVA0076:
			rpkmIndex = 11;
			chrIndex = 5;
			// ESCA-JAVA0076:
			startIndex = 6;
			// ESCA-JAVA0076:
			endIndex = 7;

		} else if (expressionType.toLowerCase().contains("intron")){
			// ESCA-JAVA0076:
			rpkmIndex = 16;
			chrIndex = 5;
			// ESCA-JAVA0076:
			startIndex = 6;
			// ESCA-JAVA0076:
			endIndex = 7;
		} else {
			LB.error("2 invalid expression type " + expressionType);
			LB.die();
		}

		/**
		 * the .transcript.normalized file contains:
		 * 
		 * ENSG00000000457	merged_ENSG00000000457	1	168088839	168129670	-	3036	37796	2842.8	213210	328.36	24627	70.2273	5.8248	11.0926	SCYL3	protein_coding	Protein-associating_with_the_carboxyl-terminal_domain_of_ezrin_(Ezrin-binding_protein_PACE-1)(SCY1-like_protein_3)_[Source:UniProtKB/Swiss-Prot;Acc:Q8IZE3]
		-column 1:  gene id
		-column 2:  transcript id or "merged_<gene_id>" if the analysis was performed in collapse mode
		-column 3:  chromosome
		-column 4:  start of the transcript (relative to the positive strand, so start<end)
		-column 5:  end of the transcript (relative to the positive strand, so start<end)
		-column 6:  strand of the annotation ("+" or "-")
		-column 7:  sum of the length of all exons in this transcript or collapsed gene
		-column 8:  sum of the length of all introns in this transcript or collapsed gene
		-column 9:  number of fractional reads inside this merged_gene or transcript's exons 
			(sum of the fraction of each read inside all exons)
		-column 10: total coverage across all the exons in this merged_gene or transcript 
			(sum of the coverage depth at each base in all exons)
		-column 11: number of fractional reads inside this merged_gene or transcript's introns 
			(sum of the fraction of each read inside all introns)
		-column 12: total coverage across all the introns in this merged_gene or transcript 
			(sum of the coverage depth at each base in all introns)
		-column 13: average coverage over all exons -- 
			sum of the coverage depth at each base in all exons divided by the sum of the exon lengths)
		-column 14: average coverage over all introns and exons -- 
			sum of the coverage depth at each base between the merged_gene or 
			transcript's start and end divided by the number of bases between the gene's start and end
		-column 15: normalized coverage (RPKM) -- 
			(number of fractional reads in all exons in this merged gene or 
			transcript x 1000000000)/(NORM_TOTAL x sum of the length of all exons in this merged gene or transcript)
		-column 16: gene symbol (or gene id if symbol is unavailable)
		-column 17: biotype (or "-" if biotype unavailable)
		-column 18: gene description (or "-" if description is unavailable)

	The .intron.ratios.normalized file  contains:
		-column 1: gene id
		-column 2: transcript id or "merged_<gene_id>" if the analysis was performed in collapse mode
		-colomn 3: strand of the annotation ("+" or "-")
		-column 4: intron number (relative to the gene's strand)
		-column 5: "intron" (annotation type)
		-column 6: chromosome
		-column 7: start of the intron (relative to the positive strand, so start<end)
		-column 8: end of the intron (relative to the positive strand, so start<end)
		-column 9: number of fractional reads inside this intron's boundaries (sum of the fraction of each read inside this region)
		-column 10: total coverage across this intron (sum of the coverage depth at each base in this intron)
		-column 11: collapsed gene or transcript length
		-column 12: average coverage of the collapsed gene or transcript
		-column 13: intron length
		-column 14: average coverage inside this intron-- total coverage across this intron divided by the intron's length
		-column 15: intron-to-gene coverage ratio: 
			average intron coverage divided by the average collapsed gene or transcript coverage
		-column 16: duplicate of column 14
		-column 17: normalized average coverage inside this intron (RPKM) -- 
			(number of this intron's fractional reads x 1000000000) / (NORM_TOTAL x intron length)


	The .exon.normalized file  contains:
		-column 1: gene id
		-column 2: transcript id or "merged_<gene_id>" if the analysis was performed in collapse mode
		-colomn 3: strand of the annotation ("+" or "-")
		-column 4: exon number (relative to the gene's strand)
		-column 5: "exon" (annotation type)
		-column 6: chromosome
		-column 7: start of the exon (relative to the positive strand, so start<end)
		-column 8: end of the exon (relative to the positive strand, so start<end)
		-column 9: number of fractional reads inside this exon's boundaries (sum of the fraction of each read inside this region)
		-column 10: total coverage across this exon (sum of the coverage depth at each base in this exon)
		-column 11: average coverage inside this exon-- total coverage across this exon divided by the exon's length
		-column 12: normalized average coverage inside this exon (RPKM) -- 
			(number of this exon's fractional reads x 1000000000) / (NORM_TOTAL x exon length)

		 */

		FileIn in = new FileIn (LB, inputFile, "\t", true);		
		String [] line = null;

		LB.debug(inputFile);
		while ((line = in.get_next()) != null){
			String chr = line[chrIndex];
			int start = 0, end = 0;
			float rpkm = (float) 0.0;
			if (chr.equals("-") || chr.equals("+") ){
				//using oldformat
				chr = line[oldchrIndex];
				start = Integer.valueOf(line[oldstartIndex]);
				end = Integer.valueOf(line[oldendIndex]);
				rpkm = Float.valueOf(line[oldrpkmIndex]);
			} else {
				start = Integer.valueOf(line[startIndex]);
				end = Integer.valueOf(line[endIndex]);
				rpkm = Float.valueOf(line[rpkmIndex]);
			}

			for (GenomeCoordinate g:geneCoordinates){
				if (!chr.equals(g.getChromosome())){
					continue;
				}
				int overlap = VariationUtils.getOverlap(start, end, g.getStart(), g.getEnd());
				float ratio = overlap/(float) (end - start + 1);

				if (ratio > 0){
					//ratio will be negative if regions dont overlap
					String key = g.toString();
					if (!results.containsKey(key)){
						results.put(key, (float) 0.0);
					}
					results.put(key, results.get(key) + ratio*rpkm);
				}
			}
		}
		in.close();
		return results;
	}

	/**
	 * get the transcription data path for a library
	 * @param LB
	 * @param libName
	 * @param transcriptDataPath
	 * @param expressionType
	 * @return
	 */
	@SuppressWarnings("unused")
	private static String getTranscriptionDataPath (Log_Buffer LB, String libName, String transcriptDataPath, String expressionType) {
		if (!VariationDButils.ready()){
			LB.error("variationDButils in not initialized");
			LB.die();
		}

		LibraryInfo li = VariationDButils.getLibraryRecord(libName);
		String matched = null;
		if (!li.getProtocol().toLowerCase().contains("transc")){
			//need to the matching transcriptome
			for (String ml:VariationDButils.getMatchingLibraries(libName)){
				LibraryInfo lm = VariationDButils.getLibraryRecord(ml);
				if (lm.getCancer() && lm.getProtocol().toLowerCase().contains("transc")){
					matched = ml;
					break;
				}
			}
		} else {
			matched = libName;
		}

		if (matched == null){
			LB.warning("no matching transcriptome library was found for " + libName );
			return null;
		}

		//need to get the path

		//String path = getLatestExpressionPath(transcriptDataPath + "/" + matched);
		
		// new path /projects/wtsspipeline/analysis/HS2639/coverage/hg18/ensembl_homo_sapiens_core_54_36p/production_v1.0
		String path = transcriptDataPath + "/" + matched + "/coverage/hg18/ensembl_homo_sapiens_core_54_36p/production_v1.0/";
		if (path == null){
			LB.error("no data directory found for library " + matched + " in " + transcriptDataPath);
			return null;
		}

		String ext = "";

		if (expressionType.toLowerCase().contains("transcript")){
			ext = "transcript.normalized";
		} else if (expressionType.toLowerCase().contains("exon")){
			ext = "exon.normalized";
		} else if (expressionType.toLowerCase().contains("intron")){
			ext = "intron.ratios.normalized";
		} else {
			LB.error("3 invalid expression type " + expressionType);
			LB.die();
		}

		String libPath = null;
		for (String f:Utils.getFilesInDir(path)){
			if (f.endsWith(ext)){
				libPath = path + "/" + f;
				break;
			}
		}

		if (libPath == null){
			LB.error("no " + ext + " data file found for library " + matched + " in " + transcriptDataPath);
			return null;

		}
		return libPath;
	}

	public static HashMap <String, Float> getTranscriptExpressionDataPerLibraryName 
	(Log_Buffer LB, String libName, String transcriptDataPath, HashSet <String> geneIds, String expressionType){

		String libPath = getTranscriptionDataPath (LB, libName, transcriptDataPath, expressionType);
		if (libPath == null || libPath.length() == 0){
			return null;
		}
		//need to get the transcrtome library name first.
		return getTranscriptExpressionDataPerLibraryPath (LB, libPath, geneIds, expressionType);
	}

	/**
	 * returns the gene expression data for a set of input genomic coordinate in a library 
	 * @param LB
	 * @param libName
	 * @param transcriptDataPath
	 * @param geneCoordinates
	 * @param expressionType
	 * @return
	 */
	public static HashMap <String, Float> getTranscriptExpressionDataPerLibraryName 
	(Log_Buffer LB, String libName, String transcriptDataPath, ArrayList <GenomeCoordinate> geneCoordinates, String expressionType){

		String libPath = getTranscriptionDataPath (LB, libName, transcriptDataPath, expressionType);
		if (libPath == null || libPath.length() == 0){
			return null;
		}

		//need to get the transcrtome library name first.
		return getTranscriptExpressionDataPerLibraryPath (LB, libPath, geneCoordinates, expressionType);
	}

	/**
	 * returns the gene expression data of a set of gene ids for a set of libraries
	 * @param LB
	 * @param libNames
	 * @param transcriptDataPath
	 * @param geneIds
	 * @param expressionType
	 * @return
	 */
	public static HashMap <String, HashMap <String, Float>> getTranscriptExpressionData
	(Log_Buffer LB, HashSet <String> libNames, String transcriptDataPath, HashSet <String> geneIds, String expressionType){

		HashMap <String, HashMap <String, Float>> results = new HashMap <String, HashMap <String, Float>>  ();

		for (String libName:libNames){
			String libPath = getTranscriptionDataPath (LB, libName, transcriptDataPath, expressionType);
			if (libPath == null || libPath.length() == 0){
				continue;
			}
			//LB.debug("libPath:" + libPath);

			results.put(libName, getTranscriptExpressionDataPerLibraryPath (LB, libPath, geneIds, expressionType));
		}

		return results;
	}

	/**
	 * returns the gene expression data of a set of geonome coordinates for a set of libraries
	 * @param LB
	 * @param libNames
	 * @param transcriptDataPath
	 * @param geneCoordinates
	 * @param expressionType
	 * @return
	 */
	public static HashMap <String, HashMap <String, Float>> getTranscriptExpressionData
	(Log_Buffer LB, HashSet <String> libNames, String transcriptDataPath, ArrayList <GenomeCoordinate> geneCoordinates, String expressionType){

		HashMap <String, HashMap <String, Float>> results = new HashMap <String, HashMap <String, Float>>  ();
		
		for (String libName:libNames){
			String libPath = getTranscriptionDataPath (LB, libName, transcriptDataPath, expressionType);
			if (libPath == null || libPath.length() == 0){
				continue;
			}

			results.put(libName, getTranscriptExpressionDataPerLibraryPath (LB, libPath, geneCoordinates, expressionType));
		}
		LB.debug(results.keySet().size() + " samples with transcription data found");
		return results;
	}

	/**
	 * returns the average coverage in the given region in the set of given samples.
	 * @param LB
	 * @param libraryBamPath
	 * @param reg
	 * @param genomePath
	 * @param constantFile
	 * @return
	 */
	public static HashMap <String, Float> getAverageCoverageInRegion(Log_Buffer LB, HashMap <String, String> libraryBamPath, GenomeCoordinate reg, String genomePath, String constantFile){
		HashMap <String, Float> results = new HashMap <String, Float> ();

		for (String lib:libraryBamPath.keySet()){
			
			BAMBrowser bb = BAMBrowser.getInstance(LB, libraryBamPath.get(lib), libraryBamPath.get(lib) + ".bai", genomePath, constantFile);

			if (bb == null){
				LB.error("cannot initiate a bam browser for " + libraryBamPath.get(lib));
				continue;
			}
			/*
			LB.debug("get coverage for " + lib);
			LB.debug("bam " + libraryBamPath.get(lib) + "\t" + reg.toString());
			float averageCov = bb.getAverageCoverage(reg.getChromosome(), reg.getStart(), reg.getEnd());
			LB.debug("coverage is " + averageCov);
			if (averageCov >= 0){
				results.put(lib, averageCov);
			}*/
			//LB.debug("get coverage for " + lib);
			//LB.debug("bam " + libraryBamPath.get(lib) + "\t" + reg.toString());
			
			short [] coverage = bb.getCoverage(reg.getChromosome(), reg.getStart(), reg.getEnd());
			float sum = 0;
			if (coverage != null){
				for (short s:coverage){
					sum += s;
				}

				results.put(lib, sum/coverage.length);
				//LB.debug("coverage is " + sum/coverage.length);

			}
			
		}
		return results;
	}

	/**
	 * Returns the gene expression data of a set of geonome coordinates for a set of libraries. The path to the RNA data is given thourgh a text file rather than accessing the database
	 * @param LB
	 * @param libNames
	 * @param transcriptDataPath
	 * @param geneCoordinates
	 * @param expressionType
	 * @return
	 */
	public static HashMap <String, HashMap <String, Float>> getTranscriptExpressionDataNoDataBaseConnection
	(Log_Buffer LB, HashSet <String> libNames, String dataPathFile, ArrayList <GenomeCoordinate> geneCoordinates, String expressionType, boolean lazy){

		FileIn in = new FileIn (LB, dataPathFile, "\t", false);
		
		String [] line = null;
		HashMap <String, String> libNameRNAPath = new HashMap <String, String> (); //maps lib_name to RNA data path
		while ((line = in.get_next()) != null){
			//format: genome_lib_id	rna_lib_id	rna_data_path
			if (line[0].startsWith("#")){
				continue;
			}
			if (line.length > 2 && line[2].length()>1){
				if (libNames.contains(line[0])){
					libNameRNAPath.put(line[0], line[2]);
				}
				if (libNames.contains(line[1])){
					libNameRNAPath.put(line[1], line[2]);
				}
			}
		}
		
		HashMap <String, HashMap <String, Float>> results = new HashMap <String, HashMap <String, Float>>  ();
		
		for (String libName:libNames){
			String libPath = libNameRNAPath.get(libName);
			if (libPath == null || libPath.length() == 0){
				continue;
			}
			if (lazy){
				results.put(libName, getTranscriptExpressionDataPerLibraryPathLazy (LB, libPath, geneCoordinates, expressionType));
			} else {
				results.put(libName, getTranscriptExpressionDataPerLibraryPath (LB, libPath, geneCoordinates, expressionType));
			}
		}
		LB.debug(results.keySet().size() + " samples with transcription data found");
		return results;
	}

	@SuppressWarnings("unused")
	private static String getLatestExpressionPath(String dataPath) {

		//
		//wtsspipeline_v0.4.6.5
		HashMap <String, String> pathVer = new HashMap <String, String> ();
		for (String d:Utils.getFilesInDir(dataPath)){ 
			if (Utils.fileExists(dataPath+"/"+d + "/gene_coverage")){
				pathVer.put(d, d.substring(d.indexOf("_v0")));
			}
		}

		String latestVer = "";
		String latestDir = "";

		for (String d:pathVer.keySet()){
			if (latestVer.length() == 0){
				latestVer = pathVer.get(d);
				latestDir = d;

			} else {
				if (latestVer.compareTo(pathVer.get(d)) < 0){
					latestVer = pathVer.get(d);
					latestDir = d;
				}
			}
		}

		if (latestVer.length() == 0){
			return null;
		}
		//LB.debug(dataPath + "/" + latestDir + "/gene_coverage");
		return dataPath + "/" + latestDir + "/gene_coverage";

	}

	
	/**
	 * Returns the average coverage in the region for each transcriptom library in transcriptBamFileMap.
	 * Uses the bam file to extract the expressions.
	 * @param LB
	 * @param transcript
	 * @param transcriptBamFileMap 
	 * @return
	 */
	public static HashMap<String, Double> getRegionCoverage(Log_Buffer LB, Transcript transcript, HashMap<String, Tuple<String, String>> transcriptBamFileMap) {
		
		HashMap<String, Double> res = new HashMap<String, Double> ();
		for (String l:transcriptBamFileMap.keySet()){
			BAMBrowser p = BAMBrowser.getInstance(LB, transcriptBamFileMap.get(l).get_first(), transcriptBamFileMap.get(l).get_second(), GENOME_PATH, CONF_FILE);
			if (p == null){
				res.put(l, -1.0);
				continue;
			}
			short[] coverage = p.getCoverage(transcript.getChromosome(), transcript.getStart(), transcript.getEnd());
			if (coverage == null || coverage.length == 0){
				res.put(l, -1.0);
				p.close();
				continue;
			}
			
			double sum = 0;
			for (short i:coverage){
				sum += i;
			}
			res.put(l, sum / coverage.length);
			p.close();
		}

		return res;
	}

}
