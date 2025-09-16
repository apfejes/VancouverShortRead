package src.projects.VariationDatabase.Iterators;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.ArrayList;
import java.util.Iterator;
import java.util.NoSuchElementException;

import src.lib.Constants;
import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;

/**
 * @version $Revision: 3665 $
 * @author
 */
public class VCFIndelIterator implements Iterator<Indel>, IndelIterator {
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	private ArrayList <Indel> buffer;

	public VCFIndelIterator (Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;

		try {
			br = new BufferedReader(new FileReader(filename));
		} catch (FileNotFoundException e) {
			LB.error("Can't find file " + filename);
			LB.die();
		}

		buffer = new ArrayList <Indel> ();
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
		} catch (IOException io) {
			LB.warning("Could not close file");
			LB.warning("Message thrown by Java environment (may be null):"
					+ io.getMessage());
		}
		LB.notice(filename + " closed successfully");

	}
	/**
	 * Standard VCF format (missing values are represented with dots:
	 * 
	 *  
1       564460  .       C       CG      128     .       INDEL;DP=39;AF1=1;CI95=1,1;G3=1.986e-45,3.981e-21,1;DP4=4,0,35,0;MQ=36;FQ=-103;PV4=1,1,1,1      GT:PL:GQ        1/1:169,68,0:99
1       723798  .       CAGAGAGA        CAGAGA  64.4    .       INDEL;DP=3;AF1=1;CI95=0.5,1;G3=2.175e-24,5.886e-08,1;DP4=0,0,2,1;MQ=37;FQ=-43.5 GT:PL:GQ        1/1:104,9,0:72
1       728088  .       ACTCT   ACT     4.91    .       INDEL;DP=2;AF1=1;CI95=0.5,1;G3=1.835e-16,8.568e-07,1;DP4=0,0,2,0;MQ=23;FQ=-40.5 GT:PL:GQ        1/1:42,6,0:61
1       790696  .       CA      CATA    55.2    .       INDEL;DP=2;AF1=1;CI95=0.5,1;G3=1.157e-21,8.564e-07,1;DP4=0,0,1,1;MQ=47;FQ=-40.5 GT:PL:GQ        1/1:94,6,0:61
1       846600  .       CTT     CT      23.2    .       INDEL;DP=2;AF1=1;CI95=0.5,1;G3=1.833e-18,8.564e-07,1;DP4=0,0,0,2;MQ=47;FQ=-40.5 GT:PL:GQ        1/1:62,6,0:61
1       948846  .       TA      TAA     96.6    .       INDEL;DP=6;AF1=1;CI95=0.5,1;G3=1.954e-29,9.92e-10,1;DP4=0,0,6,0;MQ=43;FQ=-52.5  GT:PL:GQ        1/1:137,18,0:90
1       983133  .       GC      G       19.3    .       INDEL;DP=2;AF1=1;CI95=0.5,1;G3=4.605e-18,8.564e-07,1;DP4=0,0,2,0;MQ=41;FQ=-40.5 GT:PL:GQ        1/1:58,6,0:61
1       1289367 .       CTG     C       61.2    .       INDEL;DP=2;AF1=1;CI95=0.5,1;G3=2.906e-22,8.564e-07,1;DP4=0,0,1,1;MQ=50;FQ=-40.5 GT:PL:GQ        1/1:100,6,0:61
1       1296369 .       GACACA  GACA    52      .       INDEL;DP=4;AF1=1;CI95=0.5,1;G3=1.476e-22,6.104e-08,1;DP4=0,0,4,0;MQ=50;FQ=-46.5 GT:PL:GQ        1/1:92,12,0:72
10      12939093        .       TGGGGGGGG       TGGGGGG,TGGGGGGG        4.26    .       INDEL;DP=3;AF1=1;CI95=0.5,1;DP4=0,0,2,1;MQ=46;FQ=-40.5  GT:PL:GQ        1/1:44,9,3,40,0,37:5

Col 	 Field 	 Description
1 	CHROM 	Chromosome name
2 	POS 	1-based position. For an indel, this is the position preceding the indel.
3 	ID 	Variant identifier. Usually the dbSNP rsID.
4 	REF 	Reference sequence at POS involved in the variant. For a SNP, it is a single base.
5 	ALT 	Comma delimited list of alternative seuqence(s).
6 	QUAL 	Phred-scaled probability of all samples being homozygous reference.
7 	FILTER 	Semicolon delimited list of filters that the variant fails to pass.
8 	INFO 	Semicolon delimited list of variant information.
9 	FORMAT 	Colon delimited list of the format of individual genotypes in the following fields.
10+ 	Sample(s) 	Individual genotype information defined by FORMAT.
DP4	Number of 
	1) forward ref alleles; 
	2) reverse ref; 
	3) forward non-ref; 
	4) reverse non-ref alleles, used in variant calling. 
	Sum can be smaller than DP because low-quality bases are not counted.

	 */




	/**
	 * @return Indel object
	 */
	public Indel next() {

		if (buffer.size() != 0){
			Indel i = buffer.get(0);
			buffer.remove(0);
			return i;
		}

		String line = null;
		try {
			while ((line = br.readLine()) != null) {
				if (line.startsWith("#")) {
					continue;
				}
				this.linecount++;
				String[] elements = line.split("\t"); // -1 is for keeping the empty strings
				String [] param = elements[7].split(";");
				if (!param[0].contentEquals("INDEL")){
					//this is not an indel event.
					continue;
				}

				int coverage = -1;
				int refCov = -1;
				int indelCov = -1;

				for (String pp:param){
					if (pp.startsWith("DP=")){
						String [] p = pp.split("=");
						coverage = Integer.valueOf(p[1]);						
					}
					if (pp.startsWith("DP4=")){
						String [] p = pp.split("=");
						p = p[1].split(",");
						refCov = Integer.valueOf(p[0]) + Integer.valueOf(p[1]);
						indelCov = Integer.valueOf(p[2]) + Integer.valueOf(p[3]);						
					}
				}

				String chromosome = elements[0];
				if (chromosome.startsWith("chr")){
					chromosome = chromosome.substring(3);
				}
				int position = Integer.valueOf(elements[1]);
				String ref = elements[3];
				String altList = elements[4];
				String insSequence = "";
				char indelType = ' ';

				 // ESCA-JAVA0049: ignore excess nested depth
				for (String alt:altList.split(",")){
					int start = position;
					int length = Math.abs(ref.length() - alt.length());
					int end = start + length;


					if (ref.length() > alt.length()) {
						//this is a deletion.
						indelType = Indel.DELETE;

					} else if (ref.length() < alt.length()) {
						//this is an insertion
						indelType = Indel.INSERT;
						int i=0;
						for (;i<ref.length() && ref.charAt(i) == alt.charAt(i); i++); //to find the longest common prefix
						insSequence = "";
						for (int j = 0; j<length; j++){
							insSequence += alt.charAt(i + j);
						}

					} else {
						//I don't know what is this.
						LB.warning("Cannot determine the type of indel as the reference and " +
								"alternative sequence has equal length.");
						continue;
					}


					double conQ = -1.0;
					// ESCA-JAVA0076:
					if (!elements[6].contentEquals(".")){
						// ESCA-JAVA0076:
						conQ = Double.valueOf(elements[6]);
					}
					int zygosity = -1;

					Indel i = new Indel(chromosome, position, length, start, end,
							insSequence, "", coverage, refCov, indelCov, indelType,
							conQ, zygosity);
					buffer.add(i);
				}
				
				if (buffer.size() != 0){
					Indel i = buffer.get(0);
					buffer.remove(0);
					return i;
				}

			}
			if (line == null) {
				throw new NoSuchElementException("Could not get any more reads.");
			}
		} catch (IOException io) {
			LB.error("Error occured on line " + this.linecount);
			LB.error("Message thrown by Java environment (may be null):" + io.getMessage());
			LB.die();
		}
		LB.debug("Throwing an exception.");
		throw new NoSuchElementException("Could not get any more reads.");
	}

	public boolean hasNext() {
		try {
			return br.ready();
		} catch (IOException io) {
			LB.error("Could not determine status of IndelIterator");
			LB.error("Message thrown by Java environment (may be null):"
					+ io.getMessage());
			LB.die();
		}
		return false;
	}

	public static void main(String[] args) {
		String input = "/genesis/scratch/analysis/analysis8/A10217/meta_bwa_old/results/A10217_3_lanes_dupsFlagged.vcf";
		String output = "/home/alirezak/temp/A10217_3_lanes_dupsFlagged.vcf.out";
		LB = Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:  ignore addition of System.out to print stream.
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();

		LB.debug("running");
		FileOut out = new FileOut(LB, output, false);

		VCFIndelIterator itr = new VCFIndelIterator(LB, input);
		IterableIterator<Indel> gffi = new IterableIterator<Indel>(itr); 
		int i = 0;
		try{
			for (Indel in : gffi) {
				if (!in.getChromosome().equals("1")){
					continue;
				}

				if (i++ > 5000){
					break;
				}
				out.writeln(in.toString());
			}
		} catch (Exception e){
			
		}
		LB.debug("done");
		out.close();
		LB.close();
	}
}
