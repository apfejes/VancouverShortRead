package src.projects.MutationAnalysis;

import java.io.File;
import java.io.FileNotFoundException;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Vector;

import src.lib.CurrentVersion;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Triplet;
import src.lib.objects.Tuple;
/**
 * 
 * @author alirezak
 * @version 1.0
 * This class uses an index on a samtools pileup file to efficiently browse the pileup
 *
 */

public class PileUpBrowser {
	
	private static final int MAX_READ_LENGTH = 100;
	private static final int THIRTY_THREE = 33;

	private RandomAccessFile raf;
	private static Log_Buffer LB;
	//maps the chromosme name to the binsize and a list of <start position, pointer (byte offsets)> pairs for each bin
	private HashMap <String, Tuple <Integer, Vector<Tuple <Long, Long> >>> index;  
	
	private static HashMap <String, Tuple <Integer, Vector<Tuple <Long, Long> >>> loadIndex(String indexFile){
		
		HashMap <String, Tuple <Integer, Vector<Tuple <Long, Long> >>> index = 
			new HashMap <String, Tuple <Integer, Vector<Tuple <Long, Long> >>> ();
		FileIn in = new FileIn (LB, indexFile, "\t", true);
		String[] line = null;
		LB.debug("load index " + indexFile);
		while (true){
			if ((line = in.get_next()) == null){
				break;
			}
			if (line.length != 2) {
				LB.error("incorrect index file format. expecting to see two values in the current line");
				//LB.die();
				return null;
			}
			String chr = line[0];
			if (chr.startsWith("chr")){
				chr = chr.substring(3);
			}
			int binSize = Integer.valueOf(line[1]); 
			if (index.containsKey(chr)){
				LB.error("the index file contains more than one set of indexes for " + line[0]);
				return null;
				//LB.die();
			}
			if ((line = in.get_next()) == null){
				LB.error("incorrect index file format. expecting to see a list of indexes");
				return null;
				//LB.die();
			}
			Vector<Tuple <Long, Long> > v = new Vector<Tuple <Long, Long> >();
			for (String s: line) {
				String [] sSplit = s.split(":");
				if (sSplit.length != 2) {
					LB.error("incorrect index file format. expecting to see a pair of indexes separated by colon");
					return null;
					//LB.die();					
				}
				//System.out.println(sSplit[0] + ":" + sSplit[1]);
				Long l1 = Long.valueOf(sSplit[0]);
				Long l2 = Long.valueOf(sSplit[1]);
				l1 = l1 < 0 ? 0:l1;
				l2 = l2 < 0 ? 0:l2;
				v.add(new Tuple <Long, Long> (l1, l2));
			}
			index.put(chr, new Tuple <Integer, Vector<Tuple <Long, Long> >> (binSize, v));
		}
		in.close();
		LB.notice("Loading index done");
		return index;
	}
	
	private PileUpBrowser(RandomAccessFile raf, HashMap <String, Tuple <Integer, Vector<Tuple <Long, Long> >>> index) {
		this.raf = raf;
		this.index = index;
	}
	
	/*
	public PileUpBrowser(Log_Buffer LB, String pileupFile, String indexFile) {
		PileUpBrowser.LB = LB;
		File f = new File(pileupFile);
		try {
			raf = new RandomAccessFile(f, "r");
		} catch (FileNotFoundException e) {
			LB.error("Cannot open the pileup file " + pileupFile);
			LB.die();
		}  
		index = loadIndex(indexFile);
	}
	*/
	
	public static PileUpBrowser getInstance(Log_Buffer lob, String pileupFile,
			String indexFile) {
		LB = lob;
		File f = new File(pileupFile);
		RandomAccessFile rf = null;
		HashMap <String, Tuple <Integer, Vector<Tuple <Long, Long> >>> ind = null;
		try {
			rf = new RandomAccessFile(f, "r");
			if ((ind = loadIndex(indexFile)) == null){
				rf.close();
				return null;
			}
			
		} catch (FileNotFoundException e) {
			LB.error("Cannot open the pileup file " + pileupFile);
			return null;
		} catch (IOException e) {
			LB.error("Cannot close the Random Access file" + pileupFile);
			e.printStackTrace();
			return null;
		}  
		
		
		return new PileUpBrowser(rf, ind);
	}

	public Vector <String> get(String range) {
		String [] coordinates = range.split(":");
		if (coordinates.length > 2) {
			LB.error("incorrect addressing, use chr:start-end");
			return null;
			//LB.die();
		}
		if (coordinates.length == 1) {
			//retrieving the whole chromosome
			if (!index.containsKey(coordinates[0])){
				LB.error("the chromosome name does not exist:" + range);
				return null;
				//LB.die();
			}
			try {
				raf.seek(index.get(coordinates[0]).get_second().firstElement().get_second());
				beginnigOfLine(raf);
			} catch (IOException e) {
				LB.error("error reading pileupfile");
				return null;
				//LB.die();
			}
			Vector <String> v = new Vector <String> ();
			while (true) {
				try {
					String line = raf.readLine();
					if (line == null) {
						break;
					} else {
						String [] L = line.split("\t");
						if (!PileUpIndexBuilder.isPileUpLine(L)) {
							continue;
						}
						if (L[0].startsWith("chr")) {
							L[0] = L[0].substring(3); 
						}
						if (!L[0].equals(coordinates[0])) {
							break;
						} else {
							v.add(line);
						}
					}
				} catch (IOException e) {
					LB.error("error reading pileupfile");
					return null;
					//LB.die();
				}
			}
			return v;
		} else {
			if (!index.containsKey(coordinates[0])){
				LB.error("the chromosome name does not exist:" +  range);
				return null;
				//LB.die();
			}
			String [] R = coordinates[1].split("-");
			int start=0, end=0;
			if (R.length == 1){
				start = end = Integer.valueOf(R[0]);
			} else if (R.length == 2){
				start = Integer.valueOf(R[0]);
				end = Integer.valueOf(R[1]);
			} else {
				LB.error("incorrect addressing, use chr:start-end");
				return null;
				//LB.die();				
			}
			if (start > end ) {
				LB.error("incorrect addressing, start must be less than equal to end");
				return null;
				//LB.die();								
			}
			int binIndex = findIndexInIndex(start, index.get(coordinates[0]).get_second());
			if (binIndex >= index.get(coordinates[0]).get_second().size()) {
				LB.error("coordinates out of chromosome range");
				return null;
				//LB.die();								
			}
			try {
				//LB.debug("reading: " + coordinates[0] + "\t" + start + ":" + end);
				raf.seek(index.get(coordinates[0]).get_second().get(binIndex).get_second());
				//LB.debug("seek done");				
				beginnigOfLine(raf);
				//LB.debug("begining of the line done");
			} catch (IOException e) {
				LB.error("error reading pileupfile");
				return null;
				//LB.die();
			}
			Vector <String> v = new Vector <String> ();
			int count = 0;
			while (true) {
				try {
					String line = raf.readLine();
					if (line == null) {
						break;
					} else {
						String [] L = line.split("\t");
						if (!PileUpIndexBuilder.isPileUpLine(L)) {
							continue;
						}
						count ++;
						//LB.debug(line);
						int pos = Integer.valueOf(L[1]);
						//LB.debug("pos: " + pos + " start:" + start + " diff:" + (start - pos));
						if (L[0].startsWith("chr")) {
							L[0] = L[0].substring(3); 
						}
						if (!L[0].equals(coordinates[0])) {
							break;
						} else if (pos >= start && pos <= end){
							v.add(line);
						} else if (pos > end){
							break;
						}	
					}
				} catch (IOException e) {
					LB.error("error reading pileupfile");
					return null;
					//LB.die();
				}
			}
			//LB.debug("reading records " + count);
			return v;
			
		}
		
	}
	
	private static void beginnigOfLine(RandomAccessFile f) throws IOException {
		while (true) {
			if (f.getFilePointer() <= 0){
				f.seek(0);
				break;
			}
			f.seek(f.getFilePointer() - 1);
			char ch = (char) f.readByte();
			if (ch == '\n') {
				break;
			}
			f.seek(f.getFilePointer() - 1);
		}	
	}

	private static int findIndexInIndex(int start,
			Vector<Tuple <Long, Long> > indexVector) {
		int i = 0;
		for (Tuple <Long, Long>  t: indexVector) {
			if (start <= t.get_first()){
				break;
			}
			i++;
		}

		i = i == 0 ? 0:i-1;
		i = i < indexVector.size() ? i:indexVector.size() - 1;
		//LB.debug("key:" + indexVector.get(i).get_first() + " start:" + start);

		return i ;
	}

	
	/*
	 * This function returns the mapped read in the specified range. It returns the supporting reads in the specified 
	 * range in a vector of strings.
	 */
	
	/**
	 * @param chr
	 * @param start
	 * @param end
	 * @return alignementData
	 */
	public Triplet <ArrayList <String>, ArrayList <Integer>, ArrayList <ArrayList <Integer>> > getPileUpAlignment(
																String chr, int start, int end) {
		ArrayList <String> alignments = new ArrayList <String> ();
		ArrayList <String> activeReads = new ArrayList <String> ();
		ArrayList <Integer> mappingQuality = new ArrayList <Integer> ();
		ArrayList < ArrayList <Integer> >baseQuality = new ArrayList <ArrayList <Integer>> ();
		String reference = "";
		
		String range = chr + ":" + start + "-" + end;
		Vector <String> vs = get(range);
		if (vs == null || vs.size() == 0) {
			return null;
		}

		for (int pos = start, curIndex = 0; pos <= end; pos++){
			if (curIndex >= vs.size()) {//there is no coverage for the pos location
				reference += "0";
				continue;				
			}
			String r1 = vs.get(curIndex);
			String [] rSplit = r1.split("\t");
			int curStart = Integer.valueOf(rSplit[1]);
			if (curStart != pos) { //there is no coverage for the pos location
				reference += "0";
				continue;
			}
			curIndex++;
			String referenceBase = rSplit[2];
			int i=0;
			Vector <String> curBases = new Vector <String> ();
			Vector <String> curBaseQual = new Vector <String> ();
			int insLength = 0, qIndex = 0;
			while(i < rSplit[4].length()) {
				char c = rSplit[4].charAt(i);
				if (c == '.') {
					curBases.add(String.valueOf(Character.toUpperCase(referenceBase.charAt(0))));
					curBaseQual.add(Character.toString(rSplit[5].charAt(qIndex)) );
					qIndex++;
					i++;
				} else if (c == ',') {
					curBases.add(String.valueOf(Character.toLowerCase(referenceBase.charAt(0))));
					curBaseQual.add(Character.toString(rSplit[5].charAt(qIndex)) );
					qIndex++;
					i++;
				} else if (c == '^') {
					/* The mapping quality of the reads in the starting position are computed at the end of 
					 * base collection round. After that as a new read starts its mapping quality is added.*/ 
					if (pos != start) {
						mappingQuality.add(((short)rSplit[4].charAt(i + 1)) - THIRTY_THREE);
					}
					if (rSplit[4].charAt(i + 2) == '.') {
						curBases.add(String.valueOf(Character.toUpperCase(referenceBase.charAt(0))));
					} else {
						curBases.add(String.valueOf(Character.toLowerCase(referenceBase.charAt(0))));
					}
					curBaseQual.add(Character.toString(rSplit[5].charAt(qIndex)));
					qIndex++;
					i += 3;
				} else if (c == '$') {
					curBases.set(curBases.size()-1, curBases.lastElement() + "$");
					i++;
				} else if (c == '-') {
					int j = i + 1;
					String s = "";
					while (Character.isDigit(rSplit[4].charAt(j))) {
						s += rSplit[4].charAt(j++);
					}
					i = j + Integer.valueOf(s);
				} else if (c == '+') {
					int j = i + 1;
					String s = "";
					while (Character.isDigit(rSplit[4].charAt(j))) {
						s += rSplit[4].charAt(j++);
					}
					String ins = "", qins = "";
					for (i = j; i < j + Integer.valueOf(s); i++) {
						ins += rSplit[4].charAt(i);
						qins += "-";
					}
					if (insLength < ins.length()){
						insLength = ins.length();
					}
					curBases.setElementAt(curBases.lastElement() + ins, curBases.size() - 1);
					curBaseQual.setElementAt(curBaseQual.lastElement() + qins, curBaseQual.size() - 1);
					i = j + Integer.valueOf(s);
				} else if (c == '*') {
					curBases.add("*");
					curBaseQual.add(Character.toString(rSplit[5].charAt(qIndex)));
					qIndex++;
					i++;
				} else {
					curBases.add(Character.toString(c));
					curBaseQual.add(Character.toString(rSplit[5].charAt(qIndex)));
					qIndex++;
					i++;
				}
			}
			int curPos = 0;
			if (pos == start ) {
				//computing the mapping quality of the reads at the starting position
				curPos = pos;
				//go back and find the last curBases.length read starting signals (i.e. ^x.).
				while (mappingQuality.size() < curBases.size() && curPos >= 0) {
					int s = (curPos - MAX_READ_LENGTH) >= 0 ? curPos - MAX_READ_LENGTH : 0;
					String rr = chr + ":" + s + "-" + curPos;					
					curPos -= (MAX_READ_LENGTH + 1);
					Vector <String> vv = get(rr);
					if (vv == null || vv.size() == 0) {
						LB.error("no pileup record found for the range:"+rr);
						LB.die();
					}
					
					// ESCA-JAVA0285:vv cannot be null
					for (String v: vv) {
						if (mappingQuality.size() >= curBases.size()){
							break;
						}
						Vector <Integer> curQual = new Vector <Integer> ();
						int ii = 0;
						char [] ca = v.split("\t")[4].toCharArray();
						for (char c: ca) {
							if (c == '^') {
								curQual.add(((short)ca[ii+1]) - THIRTY_THREE);
							}
							ii ++;
						}
						for (int j=curQual.size() - 1; j >= 0 && mappingQuality.size() < curBases.size(); j--) {
							mappingQuality.add(curQual.get(j));
						}

					}
				}
			}
			Vector <String> augmentedBases = new Vector <String> ();
			int ii = 0;
			for (String t:curBases) {
				// ESCA-JAVA0064:
				int l = t.length();
				for (int jj=0; jj<insLength - l + 1; jj++) {
					t += "-";
				}
				augmentedBases.add(t);
				ii++;
			}
			reference += referenceBase;
			for (int jj=0; jj<insLength; jj++) {
				reference += "-";
			}
			if (activeReads.size() == 0) {
				for (String t:augmentedBases) {
					activeReads.add(t);
				}
				for (String qs:curBaseQual) {
					ArrayList<Integer> q = new ArrayList <Integer> ();
					for (char c:qs.toCharArray()) {
						if (c == '-' && qs.length() > 1) {
							q.add(Integer.MIN_VALUE);
						} else {
							q.add((short)c - THIRTY_THREE);
						}
					}
					baseQuality.add(q);
				}
			} else {
				ii = 0;
				int kk = 0;
				for (String t:augmentedBases) {
					String qs = curBaseQual.elementAt(kk++);
					while (ii < activeReads.size() && activeReads.get(ii).contains("$")) {
						ii++;
					}
					if (ii < activeReads.size()) {
						activeReads.set(ii, activeReads.get(ii)+ t);
						Vector <Integer> q = new Vector <Integer> ();
						for (char c:qs.toCharArray()) {
							if (c == '-' && qs.length() > 1) {
								q.add(Integer.MIN_VALUE); //there is no base quality for inserted sequences thus I set it to be -INF
							} else {
								q.add((short)c - THIRTY_THREE);
							}
						}
						baseQuality.get(ii).addAll(q);
					} else {
						for (int jj=0; jj < reference.length()-1-insLength; jj++){
							t = ' ' + t;
						}
						activeReads.add(t);
						ArrayList<Integer> q = new ArrayList <Integer> ();
						for (char c:qs.toCharArray()) {
							if (c == '-' && qs.length() > 1) {
								q.add(Integer.MIN_VALUE);
							} else {
								q.add((short)c - THIRTY_THREE);
							}
						}
						baseQuality.add(q);
					}
					ii++;
				}
			}
		}
		alignments.addAll(activeReads);
		alignments.add(0, reference);
		mappingQuality.add(0, 0); // mapping quality value for the reference.
		baseQuality.add(0, new ArrayList<Integer> ()); // base quality values for the reference.
		return new Triplet <ArrayList <String>, ArrayList <Integer>, ArrayList <ArrayList <Integer>> > 
					(alignments, mappingQuality, baseQuality);
	}

	/**
	 * the main function is for testing purposes.
	 * @param args
	 */
	public static void main(String [] args) {
		// ESCA-JAVA0179:
		Log_Buffer LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		
		PileUpBrowser p = PileUpBrowser.getInstance(LB, args[0], args[1]);
		if (p != null){
			// ESCA-JAVA0076:
			for (int i=1; i<1000000; i+= 100){
				String range = "chr19:" + i + "-" + i;

				for (String ll: p.get(range)){
					LB.debug(ll);
				}
			}
		}
		LB.die();
	}

}
