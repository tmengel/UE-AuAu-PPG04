#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent36()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-2416.726,225.6143,13701.45);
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
   
   Double_t g_avg_et2_cent36_fx1157[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent36_fy1157[8] = { 33.591, 153.596, 1087.004, 3313.822, 7010.209, 11723.22, 16520.83, 9228.934 };
   Double_t g_avg_et2_cent36_fex1157[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent36_fey1157[8] = { 0.05494151, 0.3182338, 3.014101, 12.13778, 30.51611, 57.07208, 86.49112, 50.55999 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent36_fx1157,g_avg_et2_cent36_fy1157,g_avg_et2_cent36_fex1157,g_avg_et2_cent36_fey1157);
   gre->SetName("g_avg_et2_cent36");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent361157 = new TH1F("Graph_g_avg_et2_cent361157","Graph",100,0,185.8);
   Graph_g_avg_et2_cent361157->SetMinimum(1);
   Graph_g_avg_et2_cent361157->SetMaximum(12895.54);
   Graph_g_avg_et2_cent361157->SetDirectory(nullptr);
   Graph_g_avg_et2_cent361157->SetStats(0);
   Graph_g_avg_et2_cent361157->SetLineWidth(2);
   Graph_g_avg_et2_cent361157->SetMarkerStyle(20);
   Graph_g_avg_et2_cent361157->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent361157->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent361157->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent361157->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent361157->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent361157->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent361157->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent361157->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent361157->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent361157->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent361157->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent361157->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent361157->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent361157->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent361157->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent361157->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent361157->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent361157->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent361157->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent361157->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent361157);
   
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
      tex = new TLatex(0.19,0.75,"72-74%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
