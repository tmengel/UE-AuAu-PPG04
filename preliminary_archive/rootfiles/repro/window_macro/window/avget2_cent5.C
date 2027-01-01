#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent5()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-953815.5,225.6143,5404961);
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
   
   Double_t g_avg_et2_cent5_fx1126[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent5_fy1126[8] = { 1030.526, 11419.43, 168037.8, 855710.8, 2364348, 4624566, 7204146, 4241392 };
   Double_t g_avg_et2_cent5_fex1126[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent5_fey1126[8] = { 1.182794, 14.75654, 228.0333, 1190.118, 3339.103, 6620.704, 10412.74, 6195.149 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent5_fx1126,g_avg_et2_cent5_fy1126,g_avg_et2_cent5_fex1126,g_avg_et2_cent5_fey1126);
   gre->SetName("g_avg_et2_cent5");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent51126 = new TH1F("Graph_g_avg_et2_cent51126","Graph",100,0,185.8);
   Graph_g_avg_et2_cent51126->SetMinimum(1);
   Graph_g_avg_et2_cent51126->SetMaximum(5087022);
   Graph_g_avg_et2_cent51126->SetDirectory(nullptr);
   Graph_g_avg_et2_cent51126->SetStats(0);
   Graph_g_avg_et2_cent51126->SetLineWidth(2);
   Graph_g_avg_et2_cent51126->SetMarkerStyle(20);
   Graph_g_avg_et2_cent51126->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent51126->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent51126->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent51126->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent51126->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent51126->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent51126->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent51126->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent51126->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent51126->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent51126->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent51126->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent51126->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent51126->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent51126->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent51126->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent51126->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent51126->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent51126->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent51126->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent51126);
   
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
      tex = new TLatex(0.19,0.75,"10-12%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
