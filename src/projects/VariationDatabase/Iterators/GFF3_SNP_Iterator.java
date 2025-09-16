package src.projects.VariationDatabase.Iterators;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.HashMap;
import java.util.Iterator;
import java.util.NoSuchElementException;
import java.util.Vector;

import src.lib.Constants;
import src.lib.Utilities;
import src.lib.Error_handling.GenericProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;

/**
 * @version $Revision: 3494 $
 * @author 
 */
public class GFF3_SNP_Iterator implements Iterator<SNP>, SNPIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	Vector<SNP> buffer;
	int skipped_count = 0; 
	
	
	public GFF3_SNP_Iterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		if (display_version) {
			LB.Version("GFF3 SNP Iterator", "$Revision: 3494 $");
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
			LB.notice(skipped_count + " Lines skipped by iterator for file " + filename);
			this.br.close();
		} catch (IOException io) {
			LB.warning("Could not close file");
			LB.warning("Message thrown by Java environment (may be null):" + io.getMessage());
		}
		LB.notice(filename + " closed successfully");
		
	}
	
	
	private static HashMap<String, String> process_attributes(String raw) {
		HashMap<String, String> attributes = new HashMap<String, String>(13);
		String[] Fields = raw.split(";");
		for (String field : Fields) {
			String[] values = field.split("=");
			if (values.length == 2) {
				attributes.put(values[0], values[1]);
			}
		}		
		return attributes;
	}
	
	
	// ESCA-JAVA0144:
	/** 
	 * Read in next line of the SNP file
	 * 
	 * Expected format:
	 * 
	 *
	 * 
	 * chr1    SOLiD_diBayes   SNP     811811  811811  0.000000        .       .       
	 * 			genotype=C;reference=T;coverage=8;refAlleleCounts=0;refAlleleStarts=0;
	 * 			refAlleleMeanQV=0;novelAlleleCounts=8;novelAlleleStarts=7;novelAlleleMeanQV=24;
	 * 			diColor1=33;diColor2=33;het=0;flag=
	 * chr1    SOLiD_diBayes   SNP     811842  811842  0.065570        .       .       
	 * 			genotype=Y;reference=T;coverage=17;refAlleleCounts=14;refAlleleStarts=13;
	 * 			refAlleleMeanQV=22;novelAlleleCounts=3;novelAlleleStarts=2;novelAlleleMeanQV=23;
	 * 			diColor1=10;diColor2=32;het=1;flag=
	 * chr1    SOLiD_diBayes   SNP     812367  812367  0.000000        .       .       
	 * 			genotype=Y;reference=T;coverage=19;refAlleleCounts=10;refAlleleStarts=9;
	 * 			refAlleleMeanQV=25;novelAlleleCounts=8;novelAlleleStarts=6;
	 * 			novelAlleleMeanQV=16;diColor1=13;diColor2=31;het=1;flag=
	 * chr1    SOLiD_diBayes   SNP     812380  812380  0.001738        .       .       
	 * 			genotype=Y;reference=T;coverage=23;refAlleleCounts=18;refAlleleStarts=18;
	 * 			refAlleleMeanQV=22;novelAlleleCounts=5;novelAlleleStarts=3;novelAlleleMeanQV=29;
	 * 			diColor1=00;diColor2=22;het=1;flag=
	 * chr1    SOLiD_diBayes   SNP     812423  812423  0.006147        .       .       
	 * 			genotype=Y;reference=C;coverage=25;refAlleleCounts=19;refAlleleStarts=13;
	 * 			refAlleleMeanQV=16;novelAlleleCounts=5;novelAlleleStarts=5;novelAlleleMeanQV=20;
	 * 			diColor1=10;diColor2=32;het=1;flag=
	 *
	 * Note: Martin Hirst Assures me that if (genotype is multi-base) then
	 * (genotype - reference) will only ever result in ONE POSSIBLE BASE.
	 * 
	 * elements: SeqID -> chromosome source -> always "SOLiD_diBayes" type ->
	 * "SNP" start -> start position (always the same as the end) end -> end
	 * position (always the same as the start) score -> p-value of the snp
	 * strand (not used ".") phase (not used ".")
	 * 
	 * Attributes: genotype -> IUB code for bases observe in all reads reference
	 * -> ref sequence base coverage -> total coverage at position
	 * refAlleleCounts -> times ref allele was observed at position
	 * refAlleleStarts -> number of different start positions for reads covering
	 * location with ref allele refAlleleMeanQV -> mean quality value of all ref
	 * reads covering position novelAlleleCounts -> times most abundant novel
	 * allele was observed at position novelAlleleStarts -> number of different
	 * start positions for reads with most abundant allele novelAlleleMeanQ ->
	 * mean quality value of reads with most abundant allele diColor1 -> most
	 * abundant allele in dicolor coding diColor2 -> second most abundant allele
	 * in dicolor coding Het -> 0 for homozygous, 1 for heterozygous flag ->
	 * should always be empty.
	 * 
	 * @return SNP object
	 */
	// ESCA-JAVA0049:
	public SNP next() {
		
		String line = null;
		//Since a single line can return more than one SNP, check to see if there is anything in the buffer.
		Vector<SNP> S =  new Vector<SNP>();
		if (!buffer.isEmpty()) {
			return buffer.remove(0);
		}		
		try {
			while ((line = br.readLine()) != null) {
				if (line.startsWith("#")) {
					continue;
				}
				this.linecount++;	
				String[] elements = line.split("\t");				
				String chromosome = elements[0];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				if (elements[1].compareTo("SOLiD_diBayes") != 0) {
					LB.error("Second field is not \"SOLiD_diBayes\"");
					LB.die();
				}
				if (elements[2].compareTo("SNP")!= 0) {
					LB.error("Second field is not \"SOLiD_diBayes\"");
					LB.die();
				}
				int position 	= Integer.valueOf(elements[3]);
				double qual		= Double.valueOf(elements[5]);
				HashMap<String, String> attributes = process_attributes(elements[8]);
						

				
				char ref 			= attributes.get("reference").toUpperCase().charAt(0);		
				int depth			= Integer.valueOf(attributes.get("coverage"));
				int ref_cov			= Integer.valueOf(attributes.get("refAlleleCounts"));
				int snp_cov			= Integer.valueOf(attributes.get("novelAlleleCounts"));
				int het				= Integer.valueOf(attributes.get("het"));
				//TODO: don't know what this is, at the moment
				
				char genotype	 	= attributes.get("genotype").toUpperCase().charAt(0);
				char[] alt = null;
				if (!Utilities.isBase(genotype)) {
					try {
						alt = new char[1];
						alt[0]			= Utilities.non_canonical_subtract(genotype, ref);
					} catch (GenericProcessingException e) {
						//fails to subtract
						alt = Utilities.non_canonical_expansion(genotype);
					}
				} else {
					alt = new char[1];
					alt[0] = genotype;
				}
				/*public SNP(String chr, int pos, char alt, char cannon, int obs_snp, int obs_ref, int total,
						int misc, double quality, int hetrozygous, String id)*/
				
				for (char x : alt) {
					return new SNP(
						chromosome,					/*String chr*/ 
						position,					/*int pos*/	
						x,							/*char alt*/
						ref,						/*char cannon*/
						snp_cov,					/*int obs_snp*/
						ref_cov,					/*int obs_ref*/
						depth,						/*int total*/
						-1,							/*int misc*/
						qual,						/*double quality*/
						het,						/*int hetrozygous*/
						-1,							/*String id*/
						-1,							/*cancer count */					
						-1,
						-1 );						/*aligner_id*/
				}
			}
			if (line == null) {
				throw new NoSuchElementException("Could not get any more reads.");
			}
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

}

		