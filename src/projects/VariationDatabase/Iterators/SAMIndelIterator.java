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
 * @version $Revision: 3421 $
 * @author
 */
public class SAMIndelIterator implements Iterator<Indel>, IndelIterator {
	private static final int FIELDS_EXPECTED = 13;

	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;
	private ArrayList <Indel> buffer;

	public SAMIndelIterator (Log_Buffer logbuffer, String source_file) {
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
	 * Read in next line of the Indel file
	 * 
	 * http://samtools.sourceforge.net/pileup.shtml
	 * 
	 * Expected format:
	 * 
	 * 	1(0 chrom)	13417(1 position)	*(2 always * for indels)	* /+GAGA(3 genotype)	1429(4 consensus quality)	1429(5 SNP quality)	12(6 map quality)	
	 * 			205(7 # read covering)	*(8 1st indel allele)	+GAGA(9 2nd indel allele)	178(10 1st indel allel supporting)	27(11 2nd indel allele supporting)	
	 * 			0 (12 3rd indel allele supporting)	0	0

	 * 	1	174799	*	-AA/*	29	29	17	3	-AA	*	1	2	0	0	0
	 *	1	255909	*	+TG/+TG	50	249	36	4	+TG	*	3	1	0	0	0
	 *	1	1325493	*	-AA/-A	140	148	60	18	-AA	-A	6	2	10	0	0
	 *	1	1666447	*	+GTTT/+GTTT	7	557	48	23	+GTTT	+TTT	4	1	18	18	0
	 * 
	 * note: the genotype does not determine the indel events.
	 * The first indel allele and the second indel allele are used to extract the indel events. 
	 * If any of the first or second indel alleles is a * it refers to the reference allele.
	 * 
	 * @return Indel object
	 */
	public Indel next() {

		if (!buffer.isEmpty()) {
			return buffer.remove(0);
		}
		String line = null;
		try {
			while ((line = br.readLine()) != null) {
				if (line.startsWith("#")) {
					continue;
				}
				this.linecount++;
				String[] elements = line.split("\t"); // -1 is for keeping the empty strings
				if (elements.length < 3){
					LB.error("Lack of fields in Indel file provided");
					LB.die();
				}

				while (!elements[2].contentEquals("*")) {
					if ((line = br.readLine()) != null) {
						this.linecount++;
						elements = line.split("\t");
						// ESCA-JAVA0049: too much nesting, just ignore: it's not a problem for one line.
						if (elements.length < 3) {
							LB.error("Lack of fields in Indel file provided");
							LB.die();
						}
					} else {
						throw new NoSuchElementException("Could not get any more reads.");
					}
				}

				if (elements.length < FIELDS_EXPECTED) {
					LB.error("Lack of fields in Indel file provided");
					LB.die();
				}
				
				String chromosome = elements[0];
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				int position = Integer.valueOf(elements[1]);
				String firstAllele = elements[8];
				String secondAllele = elements[9];
				Double quality = Double.valueOf(elements[5]);
				int totalCov = Integer.valueOf(elements[7]);
				int firstAlleleCov = Integer.valueOf(elements[10]);
				int secondAlleleCov = Integer.valueOf(elements[11]);
				int thirdAlleleCov = Integer.valueOf(elements[12]);
				
				if (firstAllele.contentEquals("*")){
					//one indel event.
					if (secondAllele.startsWith("+")){
						//an insertion
						String indelObs = secondAllele.substring(1);						
						Indel ind = new Indel(chromosome, position, indelObs.length(), position, position+indelObs.length(), 
								indelObs, "", totalCov, firstAlleleCov, secondAlleleCov, Indel.INSERT, quality, -1);
						buffer.add(ind);
					} else if (secondAllele.startsWith("-")){
						//a deletion
						String indelObs = secondAllele.substring(1);						
						Indel ind = new Indel(chromosome, position, indelObs.length(), position, position+indelObs.length(), 
								"", "", totalCov, firstAlleleCov, secondAlleleCov, Indel.DELETE, quality, -1);
						buffer.add(ind);
					} else {
						LB.error("indel alleles has to start with +/- ");
						LB.die();
					}

					
				} else if (secondAllele.contentEquals("*")){
					//one indel event.
					if (firstAllele.startsWith("+")){
						//an insertion
						String indelObs = firstAllele.substring(1);						
						Indel ind = new Indel(chromosome, position, indelObs.length(), position, position+indelObs.length(), 
								indelObs, "", totalCov, secondAlleleCov, firstAlleleCov, Indel.INSERT, quality, -1);
						buffer.add(ind);
					} else if (firstAllele.startsWith("-")){
						//a deletion
						String indelObs = firstAllele.substring(1);						
						Indel ind = new Indel(chromosome, position, indelObs.length(), position, position+indelObs.length(), 
								"", "", totalCov, secondAlleleCov, firstAlleleCov, Indel.DELETE, quality, -1);
						buffer.add(ind);
					} else {
						LB.error("indel alleles has to start with +/- ");
						LB.die();
					}
					
				} else {
					//two indel events.
 		
					if (secondAllele.startsWith("+")){
						//an insertion
						String indelObs = secondAllele.substring(1);						
						Indel ind = new Indel(chromosome, position, indelObs.length(), position, position+indelObs.length(), 
								indelObs, "", totalCov, thirdAlleleCov, secondAlleleCov, Indel.INSERT, quality, -1);
						buffer.add(ind);
					} else if (secondAllele.startsWith("-")){
						//a deletion
						String indelObs = secondAllele.substring(1);						
						Indel ind = new Indel(chromosome, position, indelObs.length(), position, position+indelObs.length(), 
								"", "", totalCov, thirdAlleleCov, secondAlleleCov, Indel.DELETE, quality, -1);
						buffer.add(ind);
					} else {
						LB.error("indel alleles has to start with +/- ");
						LB.die();
					}


					if (firstAllele.startsWith("+")){
						//an insertion
						String indelObs = firstAllele.substring(1);						
						Indel ind = new Indel(chromosome, position, indelObs.length(), position, position+indelObs.length(), 
								indelObs, "", totalCov, thirdAlleleCov, firstAlleleCov, Indel.INSERT, quality, -1);
						buffer.add(ind);
					} else if (firstAllele.startsWith("-")){
						//a deletion
						String indelObs = firstAllele.substring(1);						
						Indel ind = new Indel(chromosome, position, indelObs.length(), position, position+indelObs.length(), 
								"", "", totalCov, thirdAlleleCov, firstAlleleCov, Indel.DELETE, quality, -1);
						buffer.add(ind);
					} else {
						LB.error("indel alleles has to start with +/- ");
						LB.die();
					}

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
		String input = "/projects/analysis8/A10217/meta_bwa_old/A10217_3_lanes_dupsFlagged.pileup.varFilter";
		String output = "/home/alirezak/temp/A10217_3_lanes_dupsFlagged.sam.out";
		LB = Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:  ignore addition of System.out to print stream.
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();

		LB.debug("running");
		FileOut out = new FileOut(LB, output, false);

		SAMIndelIterator itr = new SAMIndelIterator(LB, input);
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
