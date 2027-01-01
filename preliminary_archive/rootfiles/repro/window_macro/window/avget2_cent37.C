#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent37()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-1929.039,225.6143,10937.89);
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
   
   Double_t g_avg_et2_cent37_fx1158[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent37_fy1158[8] = { 31.33458, 140.1887, 957.9124, 2794.96, 5724.456, 9358.675, 12970.18, 7176.026 };
   Double_t g_avg_et2_cent37_fex1158[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent37_fey1158[8] = { 0.04935193, 0.2789959, 2.554922, 10.06195, 25.10824, 46.78782, 70.79913, 41.35475 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent37_fx1158,g_avg_et2_cent37_fy1158,g_avg_et2_cent37_fex1158,g_avg_et2_cent37_fey1158);
   gre->SetName("g_avg_et2_cent37");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent371158 = new TH1F("Graph_g_avg_et2_cent371158","Graph",100,0,185.8);
   Graph_g_avg_et2_cent371158->SetMinimum(1);
   Graph_g_avg_et2_cent371158->SetMaximum(10294.54);
   Graph_g_avg_et2_cent371158->SetDirectory(nullptr);
   Graph_g_avg_et2_cent371158->SetStats(0);
   Graph_g_avg_et2_cent371158->SetLineWidth(2);
   Graph_g_avg_et2_cent371158->SetMarkerStyle(20);
   Graph_g_avg_et2_cent371158->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent371158->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent371158->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent371158->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent371158->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent371158->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent371158->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent371158->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent371158->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent371158->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent371158->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent371158->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent371158->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent371158->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent371158->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent371158->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent371158->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent371158->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent371158->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent371158->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent371158);
   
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
      tex = new TLatex(0.19,0.75,"74-76%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
