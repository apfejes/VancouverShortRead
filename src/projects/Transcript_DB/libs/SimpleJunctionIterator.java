package src.projects.Transcript_DB.libs;


import java.util.Vector;

import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;

import src.projects.Transcript_DB.objects.Junction;

/**
 * Simple Junction Iterator
 * @author VSRAP
 * @version $Revision: 3610 $
 * 
 */

public class SimpleJunctionIterator implements JunctionIterator {

	
	private static Log_Buffer LB = null;

	int linecount = 0;
	final String filename;
	Vector <Junction> buffer;
	private FileIn in;
	
	public SimpleJunctionIterator(Log_Buffer logbuffer, String source_file) {
		LB = logbuffer;
		this.filename = source_file;
		in = new FileIn (LB, source_file, " ", true);
		buffer = new Vector<Junction>();
	}
	
	public void remove() { 
	    throw new UnsupportedOperationException(); 
	}
	
	public void close(boolean verbose) {
		this.in.close();
		LB.notice(filename + " closed successfully");	
	}
	
	

	// ESCA-JAVA0277:
	public Junction next() {
		String [] line = null;
		//Since a single line can return more than one SNP, check to see if there is anything in the buffer.
		while( (line = in.get_next()) != null){
			if (!line[0].contentEquals("sum")) {
				continue;
			}
			return new Junction(line[1], Integer.valueOf(line[2]), Integer.valueOf(line[3]), Integer.valueOf(line[5]), "");
		}
		return null;
	}
	
	public static void main(String [] args){				//this main is for testing only.
		String input = "/home/rchiu/work/wtss/coverage/splicing/spanning/HS1194.txt";
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266: Ignore adding system out to print stream
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		LB.notice("running");
		SimpleJunctionIterator itr = new SimpleJunctionIterator(LB, input);
		IterableIterator<Junction> iitr = new IterableIterator<Junction>(itr);
		Integer count = 0;
		for (Junction j: iitr) {
			if (j == null) {
				break;
			}
			count ++;
			LB.notice(j.toString());
		}
		LB.notice(count.toString());
		LB.die();
	}

	@Override
	public boolean hasNext() {
		// TODO Auto-generated method stub
		return false;
	}
}
