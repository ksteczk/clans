/*
 * minattvals.java
 *
 * Created on September 2, 2005, 2:18 PM
 */
package clans.model.proteins;
/**
 *
 * @author  tancred
 */
public class MinimalAttractionValue implements Comparable<MinimalAttractionValue> {

    /** Creates a new instance of minattvals */
    public MinimalAttractionValue() {
        this.query=-1;
        this.hit=-1;
    }

    public MinimalAttractionValue(int seqLeft, int seqRight) {
        // Attraction is supposed to be symmetrical
        // So just use a cannonical representation
        // This functionality has been moved into the constructor
        if(seqLeft < seqRight) {
            this.query = seqLeft;
            this.hit   = seqRight;
        } else {
            this.query = seqRight;
            this.hit   = seqLeft;
        }
    }

    public MinimalAttractionValue(int qnum, int hnum, float att) {
        this.query=qnum;
        this.hit=hnum;
        this.att=att;
    }

    public int query;
    public int hit;
    public float att=0;

    public void setEndpoints(int u, int v) {
        this.query = u;
        this.hit = v;
    }

	/**
	 * Only depends on query and hit. Uses golden-ratio mixing to avoid
	 * diagonal collisions on (query, hit) index grids.
	 */
	@Override
	public int hashCode() {
		int h = query * 0x9E3779B9 ^ hit;
		return h ^ (h >>> 16);
	}

	@Override
	public int compareTo(MinimalAttractionValue other) {
		int cmp = Integer.compare(this.query, other.query);
		return (cmp != 0) ? cmp : Integer.compare(this.hit, other.hit);
	}

	/**
	 * True if both objects have the same value for query and hit.
	 * The val field is ignored.
	 * This way a MinimalAttractionValue object can be used as key and value
	 * in hash table. This saves memory.
	 * @param obj
	 */
	@Override
	public boolean equals(Object obj) {
		if (this == obj)
			return true;
		if (obj == null)
			return false;
		if (getClass() != obj.getClass())
			return false;

		MinimalAttractionValue other = (MinimalAttractionValue) obj;

		return (query == other.query && hit == other.hit);
	}
}
