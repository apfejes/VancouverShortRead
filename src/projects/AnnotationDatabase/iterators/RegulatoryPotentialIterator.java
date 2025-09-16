package src.projects.AnnotationDatabase.iterators;

import java.util.HashSet;
import java.util.Vector;
import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;
import src.projects.Utilities.Utils;


/**
 * Regulatory Potential extracted from the UCSC regPotential track 
 * @author alirezak
 * @version 1.0
 * 
 */

public class RegulatoryPotentialIterator implements AnnotationIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <AnnotationRecord> buffer;
	private FileIn in;
	private String chromosome;
	
	public RegulatoryPotentialIterator (Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		in = new FileIn (LB, source_file, "\t", true);
		buffer = new Vector<AnnotationRecord>();
		
		chromosome = Utils.getFileName(source_file).split("\\.")[0];
		
		if (!chromosome.startsWith("chr")){
			LB.error("file name must start with chr");
			LB.die();
		}

		chromosome = chromosome.substring(3);
		
	}
	
	public void remove() { 
	    throw new UnsupportedOperationException(); 
	}
	
	public void close(boolean verbose) {
		this.in.close();
		LB.notice(filename + " closed successfully");	
	}
	
	
	// ESCA-JAVA0277:
	/** format
	 * start end score. (chromsome extracted the file name)
	10386   10587   0.032450583
	106817  107719  0.31146622

	@return AnnotationRecord
	 */
	
	public AnnotationRecord next() {
		if (buffer.size() != 0) {
			AnnotationRecord r = buffer.firstElement();
			buffer.remove(0);
			return r;
			
		}


		String [] line = null;
		while( (line = in.get_next()) != null){
			if (line[0].startsWith("#")){
				continue;
			}
			if (line.length < 3) {
				LB.error("bad file format " + line.length + "\t" + Utils.stringArrayToString(line, "\t"));
				LB.die();
			}
		
			int start = Integer.valueOf(line[0]);
			int end = Integer.valueOf(line[1]);

			//returning the p-value as the description 
			return (new AnnotationRecord(chromosome, start, end, "", line[2]));
		}
		return null;
	}
	
	public static void main(String [] args){				//this main is for testing only.
		String input = "/projects/alirezak_prj/annotation_database/RegPotential7x/regions_w100/chrY.regPotential7X.hg18.gz.pr";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		RegulatoryPotentialIterator itr = new RegulatoryPotentialIterator(LB, input);
		IterableIterator<AnnotationRecord> iitr = new IterableIterator<AnnotationRecord>(itr);
		Integer count = 0;
		HashSet <String> uniqueNames = new HashSet <String> ();
		for (AnnotationRecord j: iitr) {
			if (j == null) {
				break;
			}
			uniqueNames.add(j.getAnnotationName());
			count ++;
			LB.notice(j.toString());
		}
		LB.notice("records: " + count.toString() + " unique targets: " + uniqueNames.size());
		LB.die();
	}

	@Override
	public boolean hasNext() {
		if (buffer.size() != 0) {
			return true;
		}
		AnnotationRecord r = next();
		if (r == null) {
			return false;
		} 
		buffer.add(r);
		return true;
	}
}
