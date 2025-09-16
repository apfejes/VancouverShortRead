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
 * @version $Revision: 3283 $
 * @author
 */
public class WtssPipeLineIndelIterator implements Iterator<Indel>, IndelIterator {
	private static boolean display_version = true;
	private static Log_Buffer LB;

	BufferedReader br = null;
	int linecount = 0;
	final String filename;

	public WtssPipeLineIndelIterator(Log_Buffer logbuffer, String source_file) {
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
/*  //comment out this unused method.
 * 
	private static HashMap<String, String> processAttributes(String raw) {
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
*/
	/**
	 * Format for WtssPipeline.  from :
	 * 
	 * /projects/wtsspipeline/analysis/HS1680/wtsspipeline_v0.4.5.2beta/bwa/indels/
	 * HS1680_3_lanes.varFilter_default_minSNVQ20.no_snps.allcols.indels.split.txt
	 * 
	 * Fields:
	 *  1 chr
	 *  2 position
	 *  3 start-end
	 *  4 indels
	 *  5 consensus quality
	 *  6 snp quality
	 *  7 root mean square
	 *  8 read coverage
	 *  9 ref coverage
	 *  10 reads support indel allele
	 *  
	 * 
	 * 1       799195  -       +G      101     101     33      66      62      4
	 * 1       803046  803047-803047   -A      27      27      48      5       3       2
	 * 1       806712  806713-806714   -TT     29      105     19      3       1       2
	 * 1       808425  -       +A      47      79      15      3       0       3
	 * 1       811225  811226-811226   -C      47      79      16      3       1       2
	 * 1       813632  -       +AT     26      26      54      4       3       1
	 * 1       813675  -       +AGAAAGAG       20      20      42      6       5       1
	 * 1       813811  813812-813815   -GGAA   53      53      27      4       3       1
	 * 1       813900  813901-813902   -GG     26      26      35      4       3       1
	 * 1       864813  -       +CCCTGGAGGACC   26      178     29      4       1       3
	 * 1       890908  890909-890910   -AC     29      29      60      3       2       1
	 * 1       894993  894994-894995   -TG     29      105     60      3       1       2
	 * 1       896263  896264-896267   -CCCC   23      23      50      5       4       1
	 * 1       938709  -       +A      37      389     46      13      3       10
	 * 1       968466  968467-968468   -CT     26      26      55      4       3       1
	 * 1       974010  974011-974021   -AAAAAAAAAAA    47      187     29      3       0       3
	 * 1       976145  -       +GACA   26      26      39      4       3       1
	 * 1       977156  -       +T      27      27      37      5       3       2
	 * 1       1094191 1094192-1094192 -T      49      49      48      15      14      1
	 * 1       1136730 1136731-1136732 -TG     23      23      29      5       4       1
	 * 1       1148304 1148305-1148306 -CA     17      358     53      7       2       5
	 * 1       1182131 1182132-1182133 -AA     157     157     42      9       7       2
	 * 1       1215374 1215375-1215375 -G      24      24      42      3       2       1
	 * 1       1222975 1222976-1222977 -GT     169     169     45      7       4       3
	 * 1       1224625 1224626-1224626 -G      19      159     57      7       1       6
	 * 1       1257188 -       +C      92      130     60      10      6       4
	 * 1       1266836 -       +ACAC   726     726     53      24      13      10
	 * 1       1279230 1279231-1279232 -TG     526     526     54      40      31      9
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
				String[] elements = line.split("\t");
				String chromosome = elements[0];
				int position = Integer.valueOf(elements[1]);
				int start = 0;
				int end = 0;
				if (elements[2].equalsIgnoreCase("-")) {
					start = position;
					end = position;
				} else {
					String[] se = elements[2].split("-");
					start = Integer.valueOf(se[0]);
					end = Integer.valueOf(se[1]);
				}
				char indel_type = ' ';
				if (elements[3].startsWith("+")) {
					indel_type = Indel.INSERT;
				} else if (elements[3].startsWith("-")) {
					indel_type = Indel.DELETE;
				}
				String sequence = elements[3].substring(1);
				if (indel_type != Indel.INSERT && indel_type != Indel.DELETE) {
					LB.error("Error on line: " + this.linecount);
					LB.error("This line appears not to be a deletion or an insertion!  " +
							"Please fix the input file before continuing.");
					LB.error("line = " + line);
				}
				int conQ = Integer.valueOf(elements[4]);
			//	int snpQ = Integer.valueOf(elements[5]);
			//	int rmsQ = Integer.valueOf(elements[6]);
				int totalCov = Integer.valueOf(elements[7]);
				int refCov = Integer.valueOf(elements[8]);
				int indelCov = Integer.valueOf(elements[9]);
				int length = sequence.length();
				if (chromosome.startsWith("chr")) {
					chromosome = chromosome.substring(3);
				}
				
				Indel i = new Indel(chromosome, start, length, start, end,
						sequence, "", totalCov, refCov, indelCov, indel_type,
						conQ, -1);
				return i;
			}
			if (line == null) {
				//LB.debug("Throwing an exception.");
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
		String input = "/home/pubseq/seqdev/SOLiD/small_indel_predictions/WT002_indel-candidate-list-new.gff";
		String output = "/home/alirezak/temp/indel.itr.text";
		LB = Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:  ignore addition of System.out to print stream.
		LB.addPrintStream(System.out);
		FileOut out = null;
		out = new FileOut(LB, output, display_version);
		LB.notice("running");
		WtssPipeLineIndelIterator itr = new WtssPipeLineIndelIterator(LB, input);
		IterableIterator<Indel> gffi = new IterableIterator<Indel>(itr); 
		for (Indel in : gffi) {
			out.writeln(in.toString());
		}
	}
}
