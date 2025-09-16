package src.projects.Transcript_DB.objects;


/**
 * Object for holding junction data from the Variation Database.
 * @author afejes
 * @version $Revision: 2731 $
 */
public class Junction implements Comparable<Junction> {
	
	static final int BLANK_INT = -1;
	
	String chromosome = null;
	int start = BLANK_INT;
	int end = BLANK_INT;
	int readCount = BLANK_INT;
	String manualComment = "";
		
	public Junction(String chr, int start, int end, int readCount, String manualComment) {
		this.chromosome = chr;
		this.start = start;
		this.end = end;
		this.readCount = readCount;
		this.manualComment = manualComment;
	}
	
	public  Junction copyIndel() {
		Junction B = new Junction(
				this.chromosome,
				this.start,
				this.end,
				this.readCount,
				this.manualComment);
		return B;
	}

	/**
	 * set value of start position 
	 * @param p
	 */
	
	public void setStart(int p) {
		this.start = p;
	}

	/**
	 * set value of end position
	 * @param p
	 */
	public void setEnd(int p) {
		this.end = p;
	}

	public void setChromosome (String s){
		this.chromosome = s;
	}
	/**
	 * set value of manual comment
	 * @param s
	 */

	public void setManualComment (String s){
		this.manualComment = s; 
	}

	/**
	 * get id - accessor function;
	 * @return 
	 */
	
	public final int getStart() {
		return this.start;
	}
	
	/**
	 * get chromosome - accessor function;
	 * @return 
	 */

	public final String getChromosome(){
		return this.chromosome;
	}

	/**
	 * get start postion- accessor function;
	 * @return 
	 */

	public final int getEnd(){
		return this.end;
	}
	
	/**
	 * get manual comment - accessor function;
	 * @return 
	 */
	public final String getManualComment(){
		return this.manualComment;
	}
	
	/**
	 * get chromosome - accessor function;
	 * @return 
	 */
	public final int compareTo(Junction o) {
		return this.start - o.end;
	}
	
	
	/**
	 * get chromosome - accessor function;
	 * @return 
	 */
	public final String toString() {
		return this.chromosome + "\t" + this.start + "\t" + this.end + "\t" + this.readCount;
	}
}
