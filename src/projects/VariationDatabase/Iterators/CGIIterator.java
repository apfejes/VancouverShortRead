package src.projects.VariationDatabase.Iterators;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.Iterator;
import java.util.NoSuchElementException;
import java.util.Vector;

import src.lib.Constants;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;

/**
 * @version $Revision: 3660 $
 * @author 
 */
public class CGIIterator implements Iterator<SNP>, SNPIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;
	private static final int FIELDS_EXPECTED = 19;
	private static final int FIELD_SEVEN = 7;
	private static final int FIELD_TEN = 10;
	private boolean errorPrinted = false;
	
	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	Vector<SNP> buffer;


	public CGIIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		if (display_version) {
			LB.Version("SAMSnpIterator", "$Revision: 3660 $");
			display_version = false;
		}
		try {
			br = new BufferedReader(new FileReader(filename));
		} catch (FileNotFoundException e) {
			LB.error("Can't find file " + filename);
			LB.die();
		}
		buffer = new Vector<SNP>();
	}
	
	public boolean mark() {
		try {
			br.mark(Constants.MARK_BUFFER_SIZE);
			return true;
		} catch (IOException ioe) {
			LB.error("Could not mark Input file for read buffer.");
			return false;
		}
	}
	
	public void remove() { 
	    throw new UnsupportedOperationException(); 
	}
	
	public void close(boolean verbose) {
		try {
			this.br.close();
		} catch (IOException ioe) {
			LB.warning("Could not close file");
			LB.warning("Message thrown by Java environment (may be null):" + ioe.getMessage());
		}
		LB.notice(filename + " closed successfully");
		
	}
	
	// ESCA-JAVA0144: ignore too many fields
	/** 
	 * Read in next line of the SNP file
	 * 
	 * example file: /projects/target/ALL_dec/analysis/concordance/normal/mastervar-GS000001255-ASM.tsv
	 * 
	 * 
	 * Expected format:
	 * 
	 * #ASSEMBLY_ID    GS000001255-B37-1.10.0.26-ASM
	 * #COSMIC COSMIC v48
	 * #DBSNP_BUILD    dbSNP build 131
	 * #FORMAT_VERSION 1.5
	 * #GENERATED_AT   2011-Feb-10 17:31:46.403912
	 * #GENERATED_BY   cgatools
	 * #GENOME_REFERENCE       NCBI build 37
	 * #SAMPLE GS00332-DNA_C02
	 * #SOFTWARE_VERSION       1.3.0
	 * #SRC_SOFTWARE_VERSION   1.10.0.26
	 * #TYPE   VAR-OLPL
	 * 
	 * Fields:
	 * 1.  locus
	 * 1.  ploidy
	 * 3.  chromosome
	 * 4.  begin
	 * 5.  end
	 * 6.  zygosity
	 * 7.  varType
	 * 8.  reference
	 * 9.  allele1Seq
	 * 10. allele2Seq
	 * 11. allele1Score
	 * 12. allele2Score
	 * 13. allele1HapLink
	 * 14. allele2HapLink
	 * 15. evidenceIntervalId 
	 * 16. allele1ReadCount
	 * 17. allele2ReadCount
	 * 18. neitherAlleleReadCount
	 * 19. totalReadCount  
	 * 20. xRef
	 * 21. allele1Gene
	 * 22. allele2Gene
	 *
	 * 876     2       chr1    31843   31844   hom     snp     A       G       G       83      100      
	 * 													               385     3       3       0       3       dbsnp.86:rs806721
	 * 1078    2       chr1    47814   47815   hom     snp     A       C       C       43      94    
	 *                   457     7       7       0       7       dbsnp.100:rs2691334
	 * 1080    2       chr1    48073   48074   hom     snp     A       G       G       79      79    
	 *                   458     6       6       0       6       dbsnp.100:rs2691335
	 * 1084    2       chr1    48676   48677   het-ref snp     G       A       G       269     269   
	 *                   460     22      42      0       64
	 * 1118    2       chr1    51304   51305   half    snp     A       G       ?       38      0      
	 *                  						463     3                       3       dbsnp.100:rs2531261;dbsnp.129:
	 *                  						rs62637818;dbsnp.131:rs74970982
	 * 1204    2       chr1    59373   59374   hom     snp     A       G       G       101     101     
	 *                 							480     7       7       1       8       dbsnp.100:rs2691305;dbsnp.131:rs75062661 
	 *                        					79501:NM_001005484.1:OR4F5:PFAM:PF00001:7tm_1:CDS:MISSENSE
	 *                        			        79501:NM_001005484.1:OR4F5:PFAM:PF00001:7tm_1:CDS:MISSENSE
	 * 11118   2       chr1    554516  554517  hom     snp     G       A       A       164     164     
	 *               						  	3264    71      71      6       77      dbsnp.86:rs1117205
	 *                       					100131754:XR_078214.1:
	 *                       					LOC100131754::::INTRON:UNKNOWN-INC;100288418:XM_002342023.1:
	 *                       					LOC100288418::::TSS-UPSTREAM:UNKNOWN-INC;100288578:XR_078216.1:
	 *                       					LOC100288578::::TSS-UPSTREAM:UNKNOWN-INC 100131754:XR_078214.1:
	 *                       					LOC100131754::::INTRON:UNKNOWN-INC;100288418:XM_002342023.1:
	 *                       					LOC100288418::::TSS-UPSTREAM:UNKNOWN-INC;100288578:XR_078216.1:
	 *                       					LOC100288578::::TSS-UPSTREAM:UNKNOWN-INC
	 * 11120   2       chr1    554724  554725  hom     snp     T       C       C       239     239     
	 *                 							3265    248     248     1       249     dbsnp.92:rs1988726      100131754:
	 *                 							XR_078214.1:LOC100131754::::INTRON:UNKNOWN-INC;100288418:XM_002342023.1:
	 *                 							LOC100288418::::TSS-UPSTREAM:UNKNOWN-INC;100288578:XR_078216.1:LOC100288578::::
	 *                 							TSS-UPSTREAM:UNKNOWN-INC 100131754:XR_078214.1:LOC100131754::::INTRON:
	 *                 							UNKNOWN-INC;100288418:XM_002342023.1:LOC100288418::::TSS-UPSTREAM:UNKNOWN-INC;
	 *                 							100288578:XR_078216.1:LOC100288578::::TSS-UPSTREAM:UNKNOWN-INC
	 * 11122   2       chr1    554730  554731  hom     snp     T       C       C       239     239     
	 *                							3265    257     257     1       258     dbsnp.92:rs1832728      100131754:
	 *                							XR_078214.1:LOC100131754::::INTRON:UNKNOWN-INC;100288418:XM_002342023.1:
	 *                							LOC100288418::::TSS-UPSTREAM:UNKNOWN-INC;100288578:XR_078216.1:LOC100288578::::
	 *                							TSS-UPSTREAM:UNKNOWN-INC 100131754:XR_078214.1:LOC100131754::::INTRON:UNKNOWN-INC;
	 *                							100288418:XM_002342023.1:LOC100288418::::TSS-UPSTREAM:UNKNOWN-INC;100288578:
	 *                							XR_078216.1:LOC100288578::::TSS-UPSTREAM:UNKNOWN-INC
	 * 11124   2       chr1    554799  554800  hom     snp     C       T       T       54      54      
	 *                							3266    351     351     1       352             100131754:XR_078214.1:
	 *                							LOC100131754::::INTRON:UNKNOWN-INC;100288418:XM_002342023.1:
	 *                							LOC100288418::::TSS-UPSTREAM:UNKNOWN-INC;100288578:XR_078216.1:
	 *                							LOC100288578::::TSS-UPSTREAM:UNKNOWN-INC 100131754:XR_078214.1:
	 *                							LOC100131754::::INTRON:UNKNOWN-INC;100288418:XM_002342023.1:
	 *                							LOC100288418::::TSS-UPSTREAM:UNKNOWN-INC;100288578:XR_078216.1:
	 *                							LOC100288578::::TSS-UPSTREAM:UNKNOWN-INC
	 *
	 * 
	 * 
	 * 1       2       chr1    0       10000   no-call complex =       ?       ?
	 * 2       2       chr1    10000   11038   no-call complex =       ?       ?
	 * 3       2       chr1    11038   11043   hom     ref     =       =       =
	 * 4       2       chr1    11043   11071   no-call complex =       ?       ?
	 * 5       2       chr1    11071   11109   hom     ref     =       =       =
	 * 6       2       chr1    11109   11137   no-call complex =       ?       ?
	 * 7       2       chr1    11137   11164   hom     ref     =       =       =
//	 * 1911753 2       chr2    52724585        52724586        het-alt snp     G       C       T       125     125     355775  
     * 																									355776  dbsnp.119:rs10165406
	 * 1925293 2       chr2    54654048        54654049        het-alt snp     T       C       G       120     71      3853040 
	 *      																							3853039 dbsnp.111:rs4510259
	 * 2016067 2       chr2    69039416        69039417        het-alt snp     T       A       G       132     132             
	 * 																							        		dbsnp.120:rs11903226
	 * 2028417 2       chr2    71111848        71111849        het-alt snp     C       G       T       142     142         
	 *             																								dbsnp.96:rs2192402
	 * 356662  2       chr1    58026290        58026291        hom     snp     G       A       A       128     128           
	 *           																								dbsnp.92:rs1856961
	 * 356666  2       chr1    58026452        58026453        hom     snp     T       G       G       91      91             
	 *          																								dbsnp.92:rs1856962
	 * 356676  2       chr1    58027347        58027348        hom     snp     C       A       A       63      119           
         																										dbsnp.100:rs2691458
	 * 356678  2       chr1    58027353        58027354        hom     snp     A       C       C       119     119            
	 *          																								dbsnp.100:rs2805859
	 * 356680  2       chr1    58027379        58027380        hom     snp     T       C       C       21      119            
	 *          																								dbsnp.100:rs2691457
	 * 356686  2       chr1    58027573        58027574        hom     snp     C       G       G       114     120              
	 *        																									dbsnp.100:rs2805860
	 * 356688  2       chr1    58027657        58027658        hom     snp     A       G       G       90      120               
	 *       																									dbsnp.100:rs2805861
	 * 356692  2       chr1    58028085        58028086        hom     snp     T       C       C       130     130               
	 *       																									dbsnp.100:rs2691454
	 * 356694  2       chr1    58028555        58028556        hom     snp     G       A       A       39      227                
	 * 																										     dbsnp.100:rs2805863
	 * 
	 * 
	 * @return SNP object
	 */
	public SNP next() {
		String line = null;
		Vector<SNP> S =  new Vector<SNP>();
		if (!buffer.isEmpty()) {
			return buffer.remove(0);
		}
		try {
			while ((line = br.readLine()) != null) {
				this.linecount++;

			//	LB.debug(line);
				
				String[] elements = line.split("\t");
				if (elements.length < FIELDS_EXPECTED) {
					if(!errorPrinted){
						LB.error("Lack of fields in SNP file provided");
						errorPrinted = true;
					}
					continue;
				}
				/*field 0*/
				//int locus = Integer.valueOf(elements[0]);
				/*field 1*/
				//ploidy = Integer.valueOf(elements[1]);
				/*field 2*/
				if (!elements[6].equals("snp")){
					continue;
				}
				String chromosome = elements[2];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				/*field 3*/
				//int start = Integer.valueOf(elements[3]);
				/*field 4*/
				int end = Integer.valueOf(elements[4]);
				/*field 5*/
				String zygosity = elements[5];
				/* Hetrozygous -1 is uncalled, 0 is homozygous, 1 is heterozygous; */
				int het1 = -1;
				int het2 = -1;
				if (zygosity.equalsIgnoreCase("het-alt")) {
					het1 = 1;
					het2 = 1;
				} else if (zygosity.equalsIgnoreCase("het-ref")) {
					het1 = 1;
					het2 = -1;
				} else if (zygosity.equalsIgnoreCase("hom")) {
					het1 = 0;
					het2 = -1;
				} else if (zygosity.equalsIgnoreCase("hap")) {
					het1 = 0;
					het2 = -1;
				} else if (zygosity.equalsIgnoreCase("half")) {
					continue;
				} else {
					LB.warning("Homozygous/Heterozygous status \""+ zygosity + "\" is undefined. (line " + linecount + ")");
					/*warning, but defaults to -1*/
				}
				/*field 6*/
				String type = elements[6];
				if (!type.equalsIgnoreCase("snp")) {
					continue;
				} 
				/*field 7*/
				if (elements[FIELD_SEVEN].length() > 1) {
					LB.error("BAD SNP CALL!");
					LB.error(line);
					//LB.die();
					continue;
				}
				
				char ref = elements[FIELD_SEVEN].toUpperCase().charAt(0);
				/*field 8*/
				char obs1 = elements[8].toUpperCase().charAt(0);
				/*field 9*/
				char obs2 = ' ';
				if (het1 != 0) {
					obs2 = elements[9].toUpperCase().charAt(0);
				}
				/*field 10*/
				int score1 = -1;
				if (isInteger(elements[FIELD_TEN])){
					score1 = Integer.valueOf(elements[FIELD_TEN]);
				}
				/*field 11*/
				
				int score2 = -1;
				// ESCA-JAVA0076:
				if (het1 != 0 && isInteger(elements[11])) {
					score2 = Integer.valueOf(elements[11]);
				}
				/*field 12 - unknown*/
				/*field 13 - unknown*/
				/*field 14 - unknown*/
				//int unk 		= Integer.valueOf(elements[14]);
				/*field 15 - # Obs allele1 */
				int cov_allele1 = -1;
				if (isInteger(elements[15])){
					cov_allele1 = Integer.valueOf(elements[15]);
				}
				/*field 16 - # Obs allele2 */
				int cov_allele2 = -1;
				if (het1 != 0 && isInteger(elements[16])) {
					cov_allele2	= Integer.valueOf(elements[16]);
				}
				/*field 18 - # Obs total*/
				int cov_total	=  -1;
				// ESCA-JAVA0076:
				if (isInteger(elements[18])){
					// ESCA-JAVA0076:
					Integer.valueOf(elements[18]);
				}
				
				/*field 17 - # Obs ref.  Note, out of order to calculate for homozygous type snps.*/
				int cov_ref	= -1;
				if (het1 != 0) {
					if(isInteger(elements[11])){
						cov_ref = Integer.valueOf(elements[11]);
					}
				} else {
					cov_ref = cov_total - cov_allele1;
				}
				
				/*field 19 - # Obs total*/
				//String notes 	= elements[19];
				
				
				int position = end;  //either start or end - I don't know which one.

				
				/*public SNP(String chr, int pos, char alt, char cannon, int obs_snp, int obs_ref, int total,
						int misc, double quality, int hetrozygous, int id, int cancer_count, int normal_count, int aligner_id) {*/
				
				if (obs2 != obs1 && obs2 != ref && obs2 != ' ') {
					S.add(new SNP(chromosome, position, obs2, ref,
							cov_allele2, cov_ref, cov_total, -1,
							score2, het2, -1, -1, -1, -1));
				}
			 	return new SNP(chromosome, position, obs1, ref,
						cov_allele1, cov_ref, cov_total, -1,
						score1, het1, -1, -1, -1, -1);
			}
			throw new NoSuchElementException("Could not get any more reads.");
		} catch (IOException io) {
			LB.error("Error occured on line " + this.linecount);
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		} catch (NumberFormatException nfe) {
			LB.error("Number format exception error occured on line " + this.linecount);
			LB.error(line);
			LB.error("Message thrown by Java environment (may be null):" + nfe.getMessage());
			LB.die();
		}
		if (S.size() > 1) {
			SNP first_snp = S.remove(0);
			buffer.addAll(S);
			return first_snp;
		} else {
			return S.firstElement();
		}
	}
	
	private boolean isInteger( String input )  
	{  
		try  
		{  
			Integer.parseInt( input );  
			return true;  
		}  
		catch( Exception e)  
		{  
			return false;  
		}  
	}  
	
	public boolean hasNext() {
		try {
			return br.ready();
		} catch (IOException io){
			LB.error("Could not determine status of SNPIterator");
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}
		return false;
	}

	//just for testing
	public static void main(String arg[]){
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		CGIIterator bcf = new CGIIterator(LB, "/projects/target/NBL_dec/analysis/tumor/mastervar-GS000001580-ASM.tsv");
		for (; ; ){
			SNP s = bcf.next();
			if (s == null){
				break;
			}
			if (s.get_chromosome().equals("9") && s.get_position() == 38425537){
				LB.debug(s.toString());
				//LB.die();
			}
			//LB.debug(s.toString() + "\t" + s.get_total_coverage());
		}
		bcf.close(false);
		LB.close();
	}

}

		