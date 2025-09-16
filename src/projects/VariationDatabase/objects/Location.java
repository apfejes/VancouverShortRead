package src.projects.VariationDatabase.objects;


/**
 * Location object
 * @author afejes
 * @version $Revision: 3449 $
 */
public class Location {

	private String chromosome;
	private int position;
	private String comment;
	private char ref;
	private char alt;
	private String id;
	
	public void set_chromosome(String chromosome) 		{	this.chromosome 	= chromosome;	}
	public void set_position(int position) 				{	this.position 		= position;		}
	public void set_comment(String comment)				{	this.comment		= comment;		}
	public void set_ref(char ref)						{	this.ref			= ref;			}
	public void set_alt(char alt)						{	this.alt			= alt;			}
	public void set_id(String id)						{	this.id				= id;			}
	
	
	public int 		get_position() 		{	return position;	}
	public String	get_comment()		{	return comment;		}
	public String	get_chromosome()	{	return chromosome;	}
	public String	get_id()			{	return id;			}
	public char 	get_ref()			{ 	return ref;			}
	public char 	get_alt()			{ 	return alt;			}
	
	
	public Location(String chromosome, int position, char ref, char alt) {
		set_chromosome(chromosome);
		set_position(position);
		set_alt(alt);
		set_ref(ref);
	}
	
	// ESCA-JAVA0138:
	public Location( String chromosome, int position, char ref, char alt, String comment, String id) {
		set_chromosome(chromosome);
		set_position(position);
		set_comment(comment);
		set_alt(alt);
		set_ref(ref);
		set_id(id);
	}
	
}
