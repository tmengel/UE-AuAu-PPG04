#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent24()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-38480.82,225.6143,218064.6);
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
   
   Double_t g_avg_et2_cent24_fx1145[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent24_fy1145[8] = { 111.3682, 756.5161, 8414.064, 37462.09, 98051.59, 186579.4, 286256.3, 167336.8 };
   Double_t g_avg_et2_cent24_fex1145[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent24_fey1145[8] = { 0.1933444, 1.633176, 21.27087, 103.5003, 282.9661, 553.4329, 861.4712, 509.6037 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent24_fx1145,g_avg_et2_cent24_fy1145,g_avg_et2_cent24_fex1145,g_avg_et2_cent24_fey1145);
   gre->SetName("g_avg_et2_cent24");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent241145 = new TH1F("Graph_g_avg_et2_cent241145","Graph",100,0,185.8);
   Graph_g_avg_et2_cent241145->SetMinimum(1);
   Graph_g_avg_et2_cent241145->SetMaximum(205237.4);
   Graph_g_avg_et2_cent241145->SetDirectory(nullptr);
   Graph_g_avg_et2_cent241145->SetStats(0);
   Graph_g_avg_et2_cent241145->SetLineWidth(2);
   Graph_g_avg_et2_cent241145->SetMarkerStyle(20);
   Graph_g_avg_et2_cent241145->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent241145->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent241145->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent241145->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent241145->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent241145->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent241145->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent241145->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent241145->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent241145->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent241145->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent241145->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent241145->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent241145->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent241145->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent241145->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent241145->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent241145->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent241145->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent241145->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent241145);
   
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
      tex = new TLatex(0.19,0.75,"48-50%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
