package src.lib.objects;

import java.util.Comparator;

/**
 * An object to hold coordinate systems for Indels
 * @author VSRAP
 * @version $Revision$
 *
 */
public class IndelCoordinates implements Comparable<IndelCoordinates> {
	
	/** Character representation  for Insertion */
	public static final char INSERTION = 'I';
	/** Character representation for Deletion */
	public static final char DELETION = 'D';
	/** Character representation for Unknown indel type. */
	public static final char UNKNOWN = 'U';
	
	public static final Comparator< IndelCoordinates > SORT_BY_ID=
		new Comparator<IndelCoordinates>() {
		public int compare(IndelCoordinates e1, 
				IndelCoordinates e2) {
			return e2.getId() - e1.getId();
		}
	};

	public static final Comparator< IndelCoordinates > SORT_BY_POSITION=
		new Comparator<IndelCoordinates>() {
		public int compare(IndelCoordinates e1, 
				IndelCoordinates e2) {
			return e2.compareToLocation(e1);
		}
	};
	
	
	// ESCA-JAVA0138: ignore too many parameter warning.
	/**
	 * Indel Coordinates
	 * @param i
	 * @param type
	 * @param chr
	 * @param s
	 * @param e
	 * @param note 
	 */
	public IndelCoordinates (int i, char type, String chr, int s, int e, String note){
		this.id = i;
		this.chromosome = chr;
		this.position = this.start = s;
		this.end = e;
		this.length = e - s + 1;
		this.type = type;
		this.note = note;
	}
	
	/**
	 * 
	 * @param i
	 * @param type
	 * @param chr
	 * @param s
	 * @param e
	 */
	public IndelCoordinates (int i, char type, String chr, int s, int e){
		this.id = i;
		this.chromosome = chr;
		this.position = this.start = s;
		this.end = e;
		this.length = e - s + 1;
		this.type = type;
		this.note = "";
	}

	//ESCA-JAVA0138: ignore too many parameter warning.
	/** 
	 * Indel Coordinates -
	 * @param i
	 * @param type
	 * @param chr
	 * @param pos
	 * @param s
	 * @param e
	 * @param len
	 * @param note
	 */
	public IndelCoordinates (int i, char type, String chr, int pos, int s, int e, int len, String note){
		this.id = i;
		this.chromosome = chr;
		this.start = s;
		this.end = e;
		this.type = type;
		this.length = len;
		this.position = pos;
		this.note = note;
	}

	/** 
	 * Indel Coordinates -
	 * @param i
	 * @param type
	 * @param chr
	 * @param pos
	 * @param s
	 * @param e
	 * @param len
	 */
	public IndelCoordinates (int i, char type, String chr, int pos, int s, int e, int len){
		this.id = i;
		this.chromosome = chr;
		this.start = s;
		this.end = e;
		this.type = type;
		this.length = len;
		this.position = pos;
		this.note = "";
	}

	private String chromosome;
	private int position;
	private int start;
	private int end;
	private int length;
	private int id;
	private char type;
	private String note;
	
	public String getChromosome () {return chromosome;}
	public int getStart () {return start;}
	public int getEnd () {return end;}
	public int getId () {return id;}
	public char getType () {return type;}
	public int getPosition () {return position;}
	public int getLength () {return length;}
	public String getNote () {return note;}
	
	public void setNote (String n) {note = n;}
	
	public int compareTo(IndelCoordinates o) {
		int t = this.chromosome.compareTo(o.chromosome);
		if (t != 0 ) {
			return t;
		}
		if (this.start > o.start){ 
			return 1; 
		}
		if (this.start < o.start){ 
			return -1; 
		}
		if (this.end > o.end){ 
			return 1; 
		}
		if (this.end < o.end){ 
			return -1; 
		}
		if (this.position > o.position){ 
			return 1; 
		}
		if (this.position < o.position){ 
			return -1; 
		}
		if (this.length > o.length){ 
			return 1; 
		}
		if (this.length < o.length){ 
			return -1; 
		}

		return 0;
	}

	public int compareToLocation(IndelCoordinates o) {
		int t = this.chromosome.compareTo(o.chromosome);
		if (t != 0 ) {
			return t;
		}
		if (this.position > o.position){ 
			return 1; 
		}
		if (this.position < o.position){ 
			return -1; 
		}
		if (this.length > o.length){ 
			return 1; 
		}
		if (this.length < o.length){ 
			return -1; 
		}
		return 0;
	}

	public static final String header() {
		return ("id" + "\t" + "type" + "\t" + "chromosome" + "\t" + "position" + "\t" 
				+ "start" + "\t" + "end" + "\t" + "length" + "\tnote");
	}

	public String toString(){
		return (id + "\t" + type + "\t" + chromosome + "\t" + position + "\t" + start + "\t" + end + "\t" + length + "\t" + note);
	}

	public String summary(){
		return ("chr:" + chromosome + " start:" + start + " end:" + end);
	}
}

