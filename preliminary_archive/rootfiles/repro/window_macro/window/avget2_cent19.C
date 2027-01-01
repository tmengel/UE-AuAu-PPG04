#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent19()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-100369.3,225.6143,568766.1);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et2_cent19_fx1140[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent19_fy1140[8] = { 197.8021, 1585.721, 19834.81, 93984.25, 252420.6, 486644.8, 752174.1, 441287.7 };
   Double_t g_avg_et2_cent19_fex1140[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent19_fey1140[8] = { 0.3146796, 3.067652, 42.96759, 215.6723, 596.0944, 1171.913, 1832.431, 1086.751 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent19_fx1140,g_avg_et2_cent19_fy1140,g_avg_et2_cent19_fex1140,g_avg_et2_cent19_fey1140);
   gre->SetName("g_avg_et2_cent19");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent191140 = new TH1F("Graph_g_avg_et2_cent191140","Graph",100,0,185.8);
   Graph_g_avg_et2_cent191140->SetMinimum(1);
   Graph_g_avg_et2_cent191140->SetMaximum(535309.3);
   Graph_g_avg_et2_cent191140->SetDirectory(nullptr);
   Graph_g_avg_et2_cent191140->SetStats(0);
   Graph_g_avg_et2_cent191140->SetLineWidth(2);
   Graph_g_avg_et2_cent191140->SetMarkerStyle(20);
   Graph_g_avg_et2_cent191140->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent191140->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent191140->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent191140->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent191140->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent191140->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent191140->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent191140->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent191140->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent191140->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent191140->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent191140->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent191140->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent191140->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent191140->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent191140->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent191140->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent191140->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent191140->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent191140->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent191140);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"38-40%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
