package src.projects.VariationDatabase.Iterators;

import java.io.BufferedReader;
import java.io.FileNotFoundException;
import java.io.FileReader;
import java.io.IOException;

import java.util.Iterator;
import java.util.NoSuchElementException;

import src.lib.Constants;
import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Indel;

/**
 * @version $Revision: 2928 $
 * @author
 */
public class CGIIndelIterator implements Iterator<Indel>, IndelIterator {
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;

	public CGIIndelIterator (Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;

		try {
			br = new BufferedReader(new FileReader(filename));
		} catch (FileNotFoundException e) {
			LB.error("Can't find file " + filename);
			LB.die();
		}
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
	 * CGI format (requested by Allan Lo):
	 * 
	 *  
	 *  0:chromosome    1:begin    2:end    3:zygosity    4:varType    5:reference    6:allele1Seq    
	 *  7:allele1Score   8:allele1ReadCount 9:neitherAlleleReadCount 10:totalReadCount 
	 *  
	 *  chr1    557104  557105  hom     del     G               73      59      2       61
	 *  chr1    558610  558610  hom     ins             CA      41      48      0       48

	 */
	
	
	
	
	/**
	 * @return Indel object
	 */
	public Indel next() {
		String line = null;
		try {
			while ((line = br.readLine()) != null) {
				if (line.startsWith("#")) {
					continue;
				}
				this.linecount++;
				String[] elements = line.split("\t", -1); // -1 is for keeping the empty strings
				String chromosome = elements[0];
				if (chromosome.startsWith("chr")){
					chromosome = chromosome.substring(3);
				}
				int position = Integer.valueOf(elements[1]);
				int start = position;
				int end = Integer.valueOf(elements[2]);
				char indelType = ' ';
				String indelSequence = "";
				if (elements[4].startsWith("ins")) {
					// ESCA-JAVA0076:magic no OK
					indelSequence = elements[6];
					indelType = Indel.INSERT;
				} else if (elements[4].startsWith("del")) {
					// ESCA-JAVA0076:magic no OK
					indelSequence = elements[6];
					indelType = Indel.DELETE;
				}
				if (indelType != Indel.INSERT && indelType != Indel.DELETE) {
					LB.error("Error on line: " + this.linecount);
					LB.error("This line appears not to be a deletion or an insertion!  " +
							"Please fix the input file before continuing.");
					LB.error("line = " + line);
				}
				int conQ = Integer.valueOf(elements[7]);
				int zygosity = elements[3].startsWith("hom") ? 0: 
					(elements[3].startsWith("het") ? 1:(elements[3].startsWith("hem") ? 2:-1));
				int totalCov = Integer.valueOf(elements[10]);
				int refCov = Integer.valueOf(elements[9]);
				int indelCov = Integer.valueOf(elements[8]);
				int length = indelSequence.length();
				
				Indel i = new Indel(chromosome, start, length, start, end,
						indelSequence, "", totalCov, refCov, indelCov, indelType,
						conQ, zygosity);
				return i;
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
		String input = "/projects/target/ALL_dec/analysis/concordance/normal/GS000001315.indel";
		String output = "/home/alirezak/temp/cgi.itr.text";
		LB = Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:  ignore addition of System.out to print stream.
		LB.addPrintStream(System.out);
		FileOut out = null;
		out = new FileOut(LB, output, false);
		LB.notice("running");
		CGIIndelIterator itr = new CGIIndelIterator(LB, input);
		IterableIterator<Indel> gffi = new IterableIterator<Indel>(itr); 
		for (Indel in : gffi) {
			out.writeln(in.toString());
		}
		out.close();
	}
}
