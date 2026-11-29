package optimvectors

import (
	"bytes"
	"encoding/json"
	"math"
	"os"
	"path/filepath"
	"strconv"
	"testing"
)

type counts struct {
	Function *int `json:"function"`
	Gradient *int `json:"gradient"`
}

type run struct {
	Problem     string   `json:"problem"`
	ID          string   `json:"id"`
	Call        string   `json:"call"`
	Start       []string `json:"start"`
	StartHex    []string `json:"start_hex"`
	Par         []string `json:"par"`
	ParHex      []string `json:"par_hex"`
	Value       []string `json:"value"`
	ValueHex    []string `json:"value_hex"`
	Gradient    []string `json:"gradient"`
	GradientHex []string `json:"gradient_hex"`
	Counts      *counts  `json:"counts"`
	Evaluations *counts  `json:"evaluations"`
	Iterations  *int     `json:"iterations"`
	Convergence *int     `json:"convergence"`
	Code        *int     `json:"code"`
	Message     *string  `json:"message"`
	Warnings    []string `json:"warnings"`
	Trace       []string `json:"trace"`
}

type file struct {
	Schema   int    `json:"schema"`
	RVersion string `json:"r_version"`
	RNG      string `json:"rng"`
	Method   string `json:"method"`
	Runs     []run  `json:"runs"`
}

var problems = []string{"rosenbrock", "beale", "helical_valley", "wood",
	"brown_dennis", "powell_singular", "freudenstein_roth"}

// runsPerProblem lists, per method file, the run ids present for each problem.
var runsPerProblem = map[string][]string{
	"neldermead": {"nelder_mead"},
	"bfgs":       {"bfgs_gr", "bfgs_nogr"},
	"cg":         {"cg_type1", "cg_type2", "cg_type3"},
	"lbfgsb":     {"lbfgsb_gr"},
	"sann":       {"sann"},
	"nlm":        {"nlm_nograd", "nlm_grad"},
	"nlminb":     {"nlminb_gr", "nlminb_nogr"},
}

// sameFloat checks that a decimal string and a hex-float string denote the
// same float64 (both exactly as R printed them).
func sameFloat(t *testing.T, where, dec, hex string) {
	t.Helper()
	d, err := strconv.ParseFloat(dec, 64)
	if err != nil {
		t.Errorf("%s: bad decimal %q: %v", where, dec, err)
		return
	}
	h, err := strconv.ParseFloat(hex, 64)
	if err != nil {
		t.Errorf("%s: bad hex float %q: %v", where, hex, err)
		return
	}
	if d != h && !(math.IsNaN(d) && math.IsNaN(h)) {
		t.Errorf("%s: decimal %q (%v) != hex %q (%v)", where, dec, d, hex, h)
	}
}

func sameVec(t *testing.T, where string, dec, hex []string, n int) {
	t.Helper()
	if len(dec) != n || len(hex) != n {
		t.Errorf("%s: want %d entries, got %d decimal / %d hex", where, n, len(dec), len(hex))
		return
	}
	for i := range dec {
		sameFloat(t, where, dec[i], hex[i])
	}
}

func TestVectors(t *testing.T) {
	dim := map[string]int{"rosenbrock": 2, "beale": 2, "helical_valley": 3,
		"wood": 4, "brown_dennis": 4, "powell_singular": 4, "freudenstein_roth": 2}
	for method, ids := range runsPerProblem {
		path := filepath.Join("data", method+".json")
		raw, err := os.ReadFile(path)
		if err != nil {
			t.Fatal(err)
		}
		var f file
		dec := json.NewDecoder(bytes.NewReader(raw))
		dec.DisallowUnknownFields()
		if err := dec.Decode(&f); err != nil {
			t.Fatalf("%s: %v", path, err)
		}
		if f.Schema != 1 || f.Method != method {
			t.Errorf("%s: schema %d method %q", path, f.Schema, f.Method)
		}
		if f.RVersion != "R version 4.6.2 (2026-10-29)" {
			t.Errorf("%s: r_version %q", path, f.RVersion)
		}
		if f.RNG != "Mersenne-Twister,Inversion,Rejection" {
			t.Errorf("%s: rng %q", path, f.RNG)
		}
		if want := len(problems) * len(ids); len(f.Runs) != want {
			t.Fatalf("%s: %d runs, want %d", path, len(f.Runs), want)
		}
		i := 0
		for _, p := range problems {
			for _, id := range ids {
				r := f.Runs[i]
				i++
				where := method + "/" + p + "/" + id
				if r.Problem != p || r.ID != id {
					t.Errorf("%s: got %s/%s", where, r.Problem, r.ID)
					continue
				}
				n := dim[p]
				if r.Call == "" || len(r.Trace) == 0 || r.Warnings == nil {
					t.Errorf("%s: missing call, trace or warnings", where)
				}
				sameVec(t, where+" start", r.Start, r.StartHex, n)
				sameVec(t, where+" par", r.Par, r.ParHex, n)
				sameVec(t, where+" value", r.Value, r.ValueHex, 1)
				switch method {
				case "nlm":
					sameVec(t, where+" gradient", r.Gradient, r.GradientHex, n)
					if r.Iterations == nil || r.Code == nil {
						t.Errorf("%s: missing iterations/code", where)
					}
				case "nlminb":
					if r.Iterations == nil || r.Convergence == nil || r.Message == nil ||
						r.Evaluations == nil || r.Evaluations.Function == nil || r.Evaluations.Gradient == nil {
						t.Errorf("%s: missing nlminb fields", where)
					}
				default:
					if r.Counts == nil || r.Counts.Function == nil || r.Convergence == nil {
						t.Errorf("%s: missing counts/convergence", where)
					}
				}
				code := r.Convergence
				if code == nil {
					code = r.Code
				}
				if code != nil && *code != 0 && method != "nlm" {
					msg := "<none>"
					if r.Message != nil {
						msg = *r.Message
					}
					t.Logf("%s: convergence %d (message %s)", where, *code, msg)
				}
			}
		}
	}
}
