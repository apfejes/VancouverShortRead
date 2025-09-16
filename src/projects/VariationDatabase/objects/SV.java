package src.projects.VariationDatabase.objects;

// ESCA-JAVA0100:
/**
 * @version $Revision: 2928 $
 * @author 
 */
public class SV implements Comparable<SV> {
	
	static final int BLANK_INT = -1;

	char type = 'z';
	String chr1 = null;
	String chr2 = null;
	int start = BLANK_INT;
	int end = BLANK_INT;
	boolean dir1 = true;
	boolean dir2 = true;
	
	// ESCA-JAVA0138:
	/**
	 * 
	 * @param type
	 * @param chr1
	 * @param chr2
	 * @param start
	 * @param end
	 * @param dir1
	 * @param dir2
	 */
	public SV(char type, String chr1, String chr2, int start, int end, boolean dir1, boolean dir2) {
		this.type = type;
		this.chr1 = chr1;
		this.chr2 = chr2;
		this.start = start;
		this.end = end;
		this.dir1 = dir1;
		this.dir2 = dir2;
	}
		
	public void set_type(char A) 			{	this.type = A;	}
	public void set_chr1(String A) 			{	this.chr1 = A;	}
	public void set_chr2(String A) 			{	this.chr2 = A;	}
	public void set_start(int A) 			{	this.start = A;	}
	public void set_end(int A) 				{	this.end = A;	}
	public void set_dir1(boolean A) 		{	this.dir1 = A;	}
	public void set_dir2(boolean A) 		{	this.dir2 = A;	}
	
	public int compareTo(SV o) {
		int t = chr1.compareTo(o.chr1);
		if (t != 0) { return t; }
		t = chr2.compareTo(o.chr2);
		if (t != 0) { return t; }
		t = this.start - o.start;
		if (t != 0) { return t; }
		t = this.end - o.end;
		if (t != 0) { return t; }
		return 0;
	}
	
	public final char get_type() 			{	return this.type;	}
	public final String get_chromosome1() 	{	return this.chr1;	}
	public final String get_chromosome2() 	{	return this.chr2;	}
	public final int get_start() 			{	return this.start;	}
	public final int get_end() 				{	return this.end;	}
	public final boolean get_dir1() 		{	return this.dir1;	}
	public final boolean get_dir2() 		{	return this.dir2;	}
 	
}