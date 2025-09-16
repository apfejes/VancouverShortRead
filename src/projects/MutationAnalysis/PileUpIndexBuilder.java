package src.projects.MutationAnalysis;

import java.io.File;
import java.io.FileNotFoundException;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.util.Vector;

import src.lib.CurrentVersion;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Tuple;
/**
 * @return: a pileup index for fast browsing
 * @author Alireza
 * @version 1
 *  
 */
public class PileUpIndexBuilder {
	private PileUpIndexBuilder(){
		
	}
	
	public static void buildPileupIndex(Log_Buffer LB, String pileupFile, String indexFile, int binSize) {
		// offset[i].get_first=position of the first read in bin i, offset[i].get_second=offset in bytes of the first read in bin i
		Vector <Tuple <Long, Long> > offsets = new Vector <Tuple <Long, Long> > ();   

		File f = new File(pileupFile);
		RandomAccessFile raf = null;
		try {
			raf = new RandomAccessFile(f, "r");
		} catch (FileNotFoundException e) {
			LB.error("Cannot open the pileup file " + pileupFile);
			LB.die();
		}  
		
		if (raf == null) {
			LB.die();
			return;
		}
		
		int curBin = 0;
		String curChr = null;
		FileOut out = new FileOut(LB, indexFile, false);
		String line = null;
		boolean firstRecord = true;

		try {
			int count = 0;
			while ( ((line = raf.readLine()) != null) && ++count < 100){
				String [] L = line.split("\t");
				if (!isPileUpLine(L)) {
					continue;
				}
				curBin++;
				if (curChr == null) {
					curChr = L[0];
				}
				if (!L[0].equals(curChr)) {
					// a new chromosome
					//writing the indexes of the current chromosome
					LB.debug("index for chromomsome " + curChr + " is built");
					out.writeln(curChr + "\t" + binSize);
					for (Tuple <Long, Long> i: offsets) {
						out.write(i.get_first() + ":" + i.get_second() + "\t");
					}
					out.writeln("");
					
					offsets.clear();
					curChr = L[0];
					curBin = 0;
					firstRecord = true;
					LB.notice("processing chromosome: " + curChr);
				} else {
					//still reading the same chromosome
					long start = Integer.valueOf(L[1]);
					if (firstRecord) {
						offsets.add(new Tuple<Long, Long> (start, raf.getFilePointer()-line.length() ));
						firstRecord = false;
					}
					if (curBin > binSize) {
						firstRecord = true;
						curBin = 0;
					}
				}
				
			}
			if (curChr != null) {
				//writing the indexes of the current chromosome
				LB.debug("index for chromomsome " + curChr + " is built");
				out.writeln(curChr + "\t" + binSize);
				for (Tuple <Long, Long> i: offsets) {
					out.write(i.get_first() + ":" + i.get_second() + "\t");
				}
				out.writeln("");
			}
			
		} catch (IOException e) {
			LB.error("reading from pileup file failed");
			LB.die();
		}
		out.close();
		try {
			raf.close();
		} catch (IOException e) {
			LB.error("closing pileup file failed");
			LB.die();
		}
	}
	
	public static boolean isPileUpLine(String [] L) {
		/*
		 * for consensus calling
		if (L[2].contains("*") || L[3].contains("*")){
			return false;
		}
		*/
		if (L[2].contains("*")){
			return false;
		}

		return true;
	}

	public static void main (String [] args) {
		Log_Buffer LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		
		LB.notice("Usage: pileupFile outputfile binSize");
		buildPileupIndex (LB, args[0], args[1], Integer.valueOf(args[2]));
		LB.notice("done");
		LB.die();
	}
	
}
