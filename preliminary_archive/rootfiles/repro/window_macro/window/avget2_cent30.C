#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent30()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-10100.36,225.6143,57242.05);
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
   
   Double_t g_avg_et2_cent30_fx1151[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent30_fy1151[8] = { 57.41857, 313.5579, 2823.387, 10903.09, 26692.9, 48977.21, 73500.03, 42488.56 };
   Double_t g_avg_et2_cent30_fex1151[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent30_fey1151[8] = { 0.1024619, 0.7095222, 8.054445, 36.54639, 97.21471, 187.3578, 289.1302, 170.3269 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent30_fx1151,g_avg_et2_cent30_fy1151,g_avg_et2_cent30_fex1151,g_avg_et2_cent30_fey1151);
   gre->SetName("g_avg_et2_cent30");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent301151 = new TH1F("Graph_g_avg_et2_cent301151","Graph",100,0,185.8);
   Graph_g_avg_et2_cent301151->SetMinimum(1);
   Graph_g_avg_et2_cent301151->SetMaximum(53874.93);
   Graph_g_avg_et2_cent301151->SetDirectory(nullptr);
   Graph_g_avg_et2_cent301151->SetStats(0);
   Graph_g_avg_et2_cent301151->SetLineWidth(2);
   Graph_g_avg_et2_cent301151->SetMarkerStyle(20);
   Graph_g_avg_et2_cent301151->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent301151->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent301151->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent301151->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent301151->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent301151->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent301151->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent301151->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent301151->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent301151->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent301151->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent301151->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent301151->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent301151->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent301151->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent301151->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent301151->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent301151->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent301151->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent301151->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent301151);
   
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
      tex = new TLatex(0.19,0.75,"60-62%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
